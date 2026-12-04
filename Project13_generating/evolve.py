
from __future__ import annotations

import bisect
import itertools
import math
import random
from collections import deque
from dataclasses import dataclass

from .config import Config, GeneSpec
from .regions import rate_for
from .tree import Node, leaf_names

BASES = "ACGT"
STOPS = {"TAA", "TAG", "TGA"}
MAX_REDRAWS = 1000


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
@dataclass
class Genome:

    seq: bytearray
    intervals: list[tuple[int, int]]
    blocks: list[tuple[int, int, str, str]]
    posmap: list[int]

    def copy(self) -> "Genome":
        return Genome(bytearray(self.seq), list(self.intervals), list(self.blocks), list(self.posmap))


def random_sequence(length: int, gc: float, rng: random.Random) -> bytearray:
    p_gc = gc / 2.0
    p_at = (1.0 - gc) / 2.0
    weights = [p_at, p_gc, p_gc, p_at]  # A C G T
    return bytearray("".join(rng.choices(BASES, weights=weights, k=length)), encoding="ascii")


def repair_stops(seq: bytearray, gene: "GeneSpec", rng: random.Random) -> int:
    positions: list[int] = []
    for start, end in gene.exons:
        positions.extend(range(start, end))
    fixed = 0
    for start in range(0, len(positions) - 2, 3):
        codon_positions = positions[start:start + 3]
        codon = "".join(chr(seq[pos]) for pos in codon_positions)
        if codon not in STOPS:
            continue
        third = codon_positions[2]
        current = chr(seq[third])
        options = [base for base in BASES
                   if base != current and (codon[:2] + base) not in STOPS]
        if options:
            seq[third] = ord(rng.choice(options))
            fixed += 1
    return fixed


def cds_layout(genome: Genome) -> tuple[bytearray, list[int]]:
    cds = bytearray()
    offsets = []
    for start, end in genome.intervals:
        offsets.append(len(cds))
        cds += genome.seq[start:end]
    return cds, offsets


def gene_to_cds(genome: Genome, pos: int, offsets: list[int]) -> int | None:
    for (start, end), offset in zip(genome.intervals, offsets):
        if start <= pos < end:
            return offset + (pos - start)
    return None


def stop_at(cds: bytearray, index: int, base: str) -> bool:
    start = (index // 3) * 3
    codon = bytearray(cds[start:start + 3])
    codon[index - start] = ord(base)
    return codon.decode("ascii") in STOPS


def has_stop(cds: bytearray) -> bool:
    for start in range(0, len(cds) - 2, 3):
        if cds[start:start + 3].decode("ascii") in STOPS:
            return True
    return False


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
def poisson(rng: random.Random, lam: float) -> int:
    if lam <= 0:
        return 0
    if lam > 40:
        value = int(round(rng.gauss(lam, math.sqrt(lam))))
        return max(value, 0)
    limit = math.exp(-lam)
    count, product = 0, 1.0
    while True:
        count += 1
        product *= rng.random()
        if product <= limit:
            return count - 1


def weighted_positions(rng: random.Random, weights: list[float], count: int) -> list[int]:
    length = len(weights)
    cumulative = list(itertools.accumulate(weights))
    total = cumulative[-1]
    if total <= 0:
        return []
    count = min(count, sum(1 for w in weights if w > 0))
    chosen: list[int] = []
    used: set[int] = set()
    attempts = 0
    limit = count * 50 + 100
    while len(chosen) < count and attempts < limit:
        attempts += 1
        target = rng.random() * total
        index = bisect.bisect_right(cumulative, target)
        if index >= length:
            index = length - 1
        if weights[index] <= 0 or index in used:
            continue
        used.add(index)
        chosen.append(index)
    return chosen


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
def genome_weights(genome: Genome, membership: dict[str, bool], terminal: bool,
                   intron_rate: float) -> list[float]:
    length = len(genome.seq)
    exonic = [False] * length
    kind = ["neutral"] * length
    clade = ["wanted"] * length
    for start, end in genome.intervals:
        for pos in range(start, min(end, length)):
            exonic[pos] = True
    for span in genome.blocks:
        start, end, block_kind, block_clade = span[0], span[1], span[2], span[3]
        for pos in range(start, min(end, length)):
            kind[pos] = block_kind
            clade[pos] = block_clade
    out = [0.0] * length
    for pos in range(length):
        weight = rate_for(kind[pos], membership.get(clade[pos], False), terminal)
        if not exonic[pos]:
            weight *= intron_rate
        out[pos] = weight
    return out


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
def apply_substitutions(genome: Genome, weights: list[float], count: int,
                        rng: random.Random, stats: dict, guard_stops: bool = True) -> None:
    cds, offsets = cds_layout(genome)
    positions = weighted_positions(rng, weights, count)
    for pos in positions:
        index = gene_to_cds(genome, pos, offsets)
        current = genome.seq[pos:pos + 1].decode("ascii")
        options = [base for base in BASES if base != current]
        if index is None or not guard_stops:
            legal = options
        else:
            legal = [base for base in options if not stop_at(cds, index, base)]
        if not legal:
            stats["skipped"] += 1
            continue
        base = rng.choice(legal)
        genome.seq[pos] = ord(base)
        if index is not None:
            cds[index] = ord(base)
        stats["applied"] += 1
        stats["distinct_sites"] = stats.get("distinct_sites", 0) + 1


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
def _region_of(genome: Genome, pos: int) -> tuple[str, int] | None:
    for index, (start, end) in enumerate(genome.intervals):
        if start <= pos < end:
            return "exon", index
    for index, (start, end) in enumerate(_introns(genome)):
        if start <= pos < end:
            return "intron", index
    return None


def _introns(genome: Genome) -> list[tuple[int, int]]:
    spans = []
    previous_end = None
    for start, end in genome.intervals:
        if previous_end is not None:
            spans.append((previous_end, start))
        previous_end = end
    return spans


CONSERVED = ("clade_conserved", "shared_outside")


def _touches_conserved(genome: Genome, pos: int, length: int, kind: str) -> bool:
    end = pos if kind == "ins" else pos + length
    for span in genome.blocks:
        if span[2] not in CONSERVED:
            continue
        if pos <= span[1] and span[0] <= end:
            return True
    return False


def _block_ok(genome: Genome, pos: int, length: int, kind: str) -> bool:
    if kind == "ins":
        for span in genome.blocks:
            start, end = span[0], span[1]
            if start <= pos < end:
                return start < pos < end
        return True
    for span in genome.blocks:
        start, end = span[0], span[1]
        if start < pos + length and pos < end:
            return start < pos and pos + length < end
    return True


def _would_stop(genome: Genome, pos: int, length: int, kind: str, payload: str) -> bool:
    trial = Genome(bytearray(genome.seq), list(genome.intervals), list(genome.blocks), list(genome.posmap))
    if kind == "ins":
        trial.seq[pos:pos] = bytearray(payload, encoding="ascii")
    else:
        del trial.seq[pos:pos + length]
    trial.intervals = _adjust_spans(genome.intervals, pos, length, kind)
    cds, _ = cds_layout(trial)
    return has_stop(cds)


def _adjust_spans(spans, pos: int, length: int, mode: str):
    out = []
    for span in spans:
        start, end = span[0], span[1]
        rest = tuple(span[2:])
        if mode == "del":
            if end <= pos:
                new = (start, end)
            elif start >= pos + length:
                new = (start - length, end - length)
            else:
                new_start = start if start < pos else pos
                new_end = end - length if end > pos + length else pos
                new = (new_start, new_end)
            if new[1] <= new[0]:
                continue
        else:
            if start >= pos:
                new = (start + length, end + length)
            elif start < pos < end:
                new = (start, end + length)
            else:
                new = (start, end)
        out.append((new[0], new[1]) + rest)
    return out


def _update_posmap(genome: Genome, pos: int, length: int, mode: str) -> None:
    if mode == "del":
        for index, current in enumerate(genome.posmap):
            if current < 0:
                continue
            if pos <= current < pos + length:
                genome.posmap[index] = -1
            elif current >= pos + length:
                genome.posmap[index] = current - length
    else:
        for index, current in enumerate(genome.posmap):
            if current >= pos:
                genome.posmap[index] = current + length


def apply_indels(genome: Genome, membership: dict[str, bool], terminal: bool,
                 branch_length: float, rng: random.Random, cfg: Config, stats: dict) -> list[dict]:
    weights = genome_weights(genome, membership, terminal, cfg.intron_rate)
    lam = branch_length * cfg.rho_indel * sum(weights)
    count = poisson(rng, lam)
    stats["k"] = count
    events: list[dict] = []
    for _ in range(count):
        for _attempt in range(MAX_REDRAWS):
            positions = weighted_positions(rng, weights, 1)
            if not positions:
                break
            pos = positions[0]
            region = _region_of(genome, pos)
            if region is None:
                continue
            where, index = region
            kind = "ins" if rng.random() < 0.5 else "del"
            if where == "exon":
                if not cfg.indel_exons:
                    stats["rejected_policy"] = stats.get("rejected_policy", 0) + 1
                    continue
                length = rng.choice([3, 6])
                start, end = genome.intervals[index]
                if not (start < pos < end):
                    stats["rejected_boundary"] = stats.get("rejected_boundary", 0) + 1
                    continue
                if kind == "del" and not (pos + length < end):
                    stats["rejected_boundary"] = stats.get("rejected_boundary", 0) + 1
                    continue
                if end - start - (length if kind == "del" else 0) < cfg.min_exon_len:
                    stats["rejected_len"] = stats.get("rejected_len", 0) + 1
                    continue
                if _touches_conserved(genome, pos, length, kind):
                    stats["rejected_conserved"] = stats.get("rejected_conserved", 0) + 1
                    continue
            else:
                length = rng.choice([1, 2, 3, 4, 5, 6, 7, 8])
                start, end = _introns(genome)[index]
                if not (start <= pos < end):
                    continue
                if kind == "del" and pos + length > end:
                    stats["rejected_boundary"] = stats.get("rejected_boundary", 0) + 1
                    continue
            if not _block_ok(genome, pos, length, kind):
                stats["rejected_block"] = stats.get("rejected_block", 0) + 1
                continue
            payload = "".join(rng.choice(BASES) for _ in range(length))
            if where == "exon" and _would_stop(genome, pos, length, kind, payload):
                stats["rejected_stop"] = stats.get("rejected_stop", 0) + 1
                continue
            block_kind = "neutral"
            for span in genome.blocks:
                if span[0] <= pos < span[1]:
                    block_kind = span[2]
                    break
            if kind == "ins":
                genome.seq[pos:pos] = bytearray(payload, encoding="ascii")
            else:
                del genome.seq[pos:pos + length]
            genome.intervals = _adjust_spans(genome.intervals, pos, length, kind)
            genome.blocks = _adjust_spans(genome.blocks, pos, length, kind)
            _update_posmap(genome, pos, length, kind)
            events.append({"pos": pos, "length": length, "kind": kind, "region": f"{where}{index + 1}"})
            stats["applied"] = stats.get("applied", 0) + 1
            stats[kind] = stats.get(kind, 0) + 1
            stats.setdefault("by_region", {}).setdefault(f"{where}{index + 1}", 0)
            stats["by_region"][f"{where}{index + 1}"] += 1
            stats.setdefault("by_block", {}).setdefault(block_kind, 0)
            stats["by_block"][block_kind] += 1
            weights = genome_weights(genome, membership, terminal, cfg.intron_rate)
            break
        else:
            stats["dropped"] = stats.get("dropped", 0) + 1
    return events


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
def evolve_gene(gene: GeneSpec, root: Node, cfg: Config) -> dict:
    from .config import clade_taxa

    rng_root = random.Random(f"{cfg.seed}|{gene.name}|root")
    ancestor = random_sequence(gene.length, cfg.gc, rng_root)
    repaired = repair_stops(ancestor, gene, rng_root)

    clades = {block.clade for block in gene.blocks if block.kind == "clade_conserved"}
    clade_sets = {name: set(clade_taxa(cfg, name)) for name in clades}

    genomes: dict[str, Genome] = {
        root.name: Genome(ancestor, list(gene.exons),
                          [(b.start, b.end, b.kind, b.clade) for b in gene.blocks],
                          list(range(gene.length)))
    }
    stats = {
        "subs": {"k": 0, "applied": 0, "skipped": 0, "by_branch": {}},
        "indels": {"k": 0, "applied": 0, "ins": 0, "del": 0, "dropped": 0,
                   "rejected_stop": 0, "rejected_len": 0, "rejected_block": 0,
                   "rejected_boundary": 0, "rejected_policy": 0,
                   "rejected_conserved": 0, "by_block": {}, "by_branch": {}},
    }
    queue = deque([root])
    while queue:
        node = queue.popleft()
        for child in node.children:
            rng = random.Random(f"{cfg.seed}|{gene.name}|{child.name}")
            genome = genomes[node.name].copy()
            below = leaf_names(child)
            membership = {name: below <= taxa for name, taxa in clade_sets.items()}
            terminal = child.is_leaf
            weights = genome_weights(genome, membership, terminal, cfg.intron_rate)
            lam = child.length * sum(weights)
            count = poisson(rng, lam)
            sub_stats = {"k": count, "applied": 0, "skipped": 0, "distinct_sites": 0}
            apply_substitutions(genome, weights, count, rng, sub_stats, guard_stops=cfg.stop_guard)
            indel_stats: dict = {}
            events = apply_indels(genome, membership, terminal, child.length, rng, cfg, indel_stats)
            genomes[child.name] = genome
            stats["subs"]["k"] += count
            stats["subs"]["applied"] += sub_stats["applied"]
            stats["subs"]["skipped"] += sub_stats["skipped"]
            stats["subs"]["by_branch"][child.name] = sub_stats
            stats["indels"]["k"] += indel_stats.get("k", 0)
            for key in ("applied", "ins", "del", "dropped", "rejected_stop", "rejected_len",
                        "rejected_block", "rejected_boundary", "rejected_policy",
                        "rejected_conserved"):
                stats["indels"][key] += indel_stats.get(key, 0)
            for block_kind, value in indel_stats.get("by_block", {}).items():
                stats["indels"].setdefault("by_block", {}).setdefault(block_kind, 0)
                stats["indels"]["by_block"][block_kind] += value
            stats["indels"]["by_branch"][child.name] = {"events": events, **indel_stats}
            queue.append(child)
    return {
        "gene": gene.name,
        "genomes": genomes,
        "stats": stats,
        "ancestor_stops_repaired": repaired,
        "lengths": {name: len(genome.seq) for name, genome in genomes.items()},
        "exons": {name: list(genome.intervals) for name, genome in genomes.items()},
        "blocks": {name: [list(span) for span in genome.blocks] for name, genome in genomes.items()},
        "posmaps": {name: list(genome.posmap) for name, genome in genomes.items()},
    }


def evolve_all(cfg: Config) -> dict:
    from .tree import parse_newick

    root = parse_newick(cfg.newick)
    return {
        "root": root,
        "genes": {gene.name: evolve_gene(gene, root, cfg) for gene in cfg.genes},
    }
