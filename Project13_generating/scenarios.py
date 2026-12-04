
from __future__ import annotations

import random
from dataclasses import dataclass

from .config import Config
from .evolve import Genome, cds_layout, has_stop
from .records import exon_records
from .sites import PAM_DISTAL, enumerate_sites

PAM_TAIL = "TGG"


@dataclass
class Copy:

    id: str
    source_gene: str
    source_spacer: str
    dest_gene: str
    mismatches: int
    payload: str
    taxa: tuple[str, ...]
    placed: dict[str, dict]

    def to_json(self) -> dict:
        return {
            "id": self.id,
            "kind": "similar_copy",
            "source_gene": self.source_gene,
            "source_spacer": self.source_spacer,
            "dest_gene": self.dest_gene,
            "mismatches": self.mismatches,
            "payload": self.payload,
            "taxa": list(self.taxa),
            "placed": self.placed,
            "note": "situation only; the label comes from scan + rules",
        }


def _mutate_distal(spacer: str, count: int, rng: random.Random) -> str:
    if count <= 0:
        return spacer
    positions = rng.sample(range(PAM_DISTAL), count)
    bases = list(spacer)
    for pos in positions:
        options = [b for b in "ACGT" if b != bases[pos]]
        bases[pos] = rng.choice(options)
    return "".join(bases)


def _fits(genome: Genome, gene_pos: int, payload: str) -> bool:
    trial = bytearray(genome.seq)
    trial[gene_pos:gene_pos + len(payload)] = bytearray(payload, encoding="ascii")
    trial_genome = Genome(trial, list(genome.intervals), list(genome.blocks), list(genome.posmap))
    cds, _ = cds_layout(trial_genome)
    return not has_stop(cds)


def would_be_positive_sources(sites, target: str, inside: set[str], outside: set[str]) -> list[str]:
    occurrences: dict[str, set[str]] = {}
    for site in sites:
        if site.gene != target:
            continue
        occurrences.setdefault(site.spacer, set()).add(site.taxon)
    return sorted(spacer for spacer, taxa in occurrences.items()
                   if inside <= taxa and not (taxa & outside))


def apply_similar_copies(evolved: dict, cfg: Config) -> list[Copy]:
    if cfg.n_similar_copies <= 0:
        return []
    exons = exon_records(evolved, cfg)
    sites = enumerate_sites(exons)
    target = cfg.target_gene
    wanted = cfg.groups["wanted"]
    scope = tuple(cfg.scopes.get("wanted", wanted))
    backgrounds = [gene.name for gene in cfg.genes if gene.name != target]
    if not backgrounds:
        return []

    every_taxon = {site.taxon for site in sites}
    inside, outside = set(scope), every_taxon - set(scope)
    primary = would_be_positive_sources(sites, target, inside, outside)
    fallback: list[str] = []
    seen = set(primary)
    for site in sites:
        if site.gene != target or site.taxon not in wanted or site.spacer in seen:
            continue
        seen.add(site.spacer)
        fallback.append(site.spacer)
    sources = primary + fallback
    if not sources:
        return [], [{"reason": "no target-gene site in a wanted taxon"}]
    rng = random.Random(f"{cfg.seed}|scenarios")

    copies: list[Copy] = []
    skipped: list[dict] = []
    occupied: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for index in range(cfg.n_similar_copies):
        spacer = sources[index % len(sources)]
        mismatches = cfg.similar_copy_mismatches[index % len(cfg.similar_copy_mismatches)]
        payload = _mutate_distal(spacer, mismatches, rng) + PAM_TAIL
        dest_gene = backgrounds[index % len(backgrounds)]
        placed: dict[str, dict] = {}
        for taxon in wanted:
            genome = evolved["genes"][dest_gene]["genomes"][taxon]
            intervals = genome.intervals
            used = occupied.setdefault((taxon, dest_gene), [])
            for _attempt in range(200):
                start, end = intervals[rng.randrange(len(intervals))]
                if end - start <= len(payload) + 2:
                    continue
                pos = rng.randrange(start + 1, end - len(payload))
                if any(pos < stop and pos + len(payload) > begin for begin, stop in used):
                    continue
                if not _fits(genome, pos, payload):
                    continue
                genome.seq[pos:pos + len(payload)] = bytearray(payload, encoding="ascii")
                used.append((pos, pos + len(payload)))
                exon_index = intervals.index((start, end))
                cds_offset = sum(e - s for s, e in intervals[:exon_index])
                placed[taxon] = {
                    "gene": dest_gene,
                    "exon": exon_index + 1,
                    "cds_start": cds_offset + (pos - start),
                    "chrom_start": pos,
                }
                break
        if len(placed) == len(wanted):
            copies.append(Copy(
                id=f"sc{index + 1}",
                source_gene=target,
                source_spacer=spacer,
                dest_gene=dest_gene,
                mismatches=mismatches,
                payload=payload,
                taxa=tuple(wanted),
                placed=placed,
            ))
        else:
            missing = [taxon for taxon in wanted if taxon not in placed]
            skipped.append({
                "id": f"sc{index + 1}",
                "reason": "no room for the copy in every wanted taxon",
                "missing": missing,
                "mismatches": mismatches,
            })
    return copies, skipped


def as_json(copies: list[Copy], skipped: list[dict] | None = None) -> dict:
    return {
        "note": "situations only - no labels; labels are derived by scan + rules",
        "items": [copy.to_json() for copy in copies],
        "skipped": list(skipped or []),
    }
