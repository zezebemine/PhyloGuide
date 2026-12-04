"""Simulated gene architecture, sequence evolution and all seven controlled sweeps."""

from dataclasses import replace
import copy
import hashlib
import itertools
import json
from pathlib import Path

from Project13_generating.config import Block, make_gene, default_v0, _uniform_tree
from .utils import write_json, sha256
from Project13_generating.evolve import evolve_all, cds_layout, has_stop
from Project13_generating.tree import scale_lengths
from Project13_searching.candidate_builder import find_pam_sites
from .adapters.normalize import revcomp

WORKLOAD_BASE = dict(span=9000, taxa=8, background_genes=2, guides=24)
WORKLOAD_AXES = {
    "span": ([3000, 9000, 21000], "Target gene span (kb)", 1000),
    "taxa": ([8, 16, 32], "Species", 1),
    "background_genes": ([2, 5, 10], "Background genes / species", 1),
    "guides": ([12, 24, 48], "Guides in batch", 1),
}
PROFILES = (
    [96, 144, 120, 180, 150, 210, 135, 240, 225],
    [120, 135, 150, 180, 90, 120, 105],
    [120, 180, 150, 240, 165, 180, 210, 150, 240, 225, 240],
)


def gene_model(name, span, profile, target=False):
    """Uneven exons (90..240 bp); uneven introns sum to the requested span."""
    total = span - sum(profile)
    weights = [5, 2, 1, 3, 1, 2, 1, 2, 1, 2][: len(profile) - 1]
    lengths = [total * w // sum(weights) for w in weights]
    lengths[-1] += total - sum(lengths)
    assert min(lengths) >= 40
    gene = make_gene(name, profile, lengths)
    if target:
        blocks = []
        # Biological plan from the production generator, spread across exons so
        # the requested proportions are not capped by one short exon.
        plan = [
            ("shared_outside", "wanted", 0.35),
            ("clade_conserved", "wanted_near", 0.08),
            ("clade_conserved", "wanted", 0.04),
            ("taxon_specific", "wanted", 0.03),
        ]
        for start, end in gene.exons:
            pos = start
            for kind, clade, fraction in plan:
                size = round((end - start) * fraction)
                if size:
                    blocks.append(Block(pos, pos + size, kind, clade))
                    pos += size
        gene = replace(gene, blocks=tuple(blocks))
    return gene


def gene_config(seed, options):
    taxa = [f"t{i:02d}" for i in range(options["taxa"])]
    budget = 0.02
    tree = _uniform_tree(
        3,
        budget,
        taxa[:2],
        taxa[2:4],
        [(f"far_{i}", taxa[i : i + 4]) for i in range(4, len(taxa), 4)],
    )
    genes = [gene_model("GENE", options["span"], PROFILES[0], True)]
    for number in range(1, options["background_genes"] + 1):
        factor = 0.8 if number % 2 else 1.2
        genes.append(
            gene_model(
                f"BG{number}",
                round(options["span"] * factor),
                PROFILES[1 if number % 2 else 2],
            )
        )
    return replace(
        default_v0(seed),
        genes=tuple(genes),
        newick=tree,
        groups={
            "wanted": tuple(taxa[:2]),
            "near": tuple(taxa[2:4]),
            "far": tuple(taxa[4:]),
        },
        scopes={
            "wanted": tuple(taxa[:2]),
            "wanted_near": tuple(taxa[:4]),
            "single": (taxa[0],),
        },
        gc=options.get("gc", 0.45),
        intron_rate=4.0,
        rho_indel=options.get("rho_indel", 0.02),
        min_exon_len=60,
        n_similar_copies=0,
        generations=3,
        per_generation=budget,
    )


BASE = {**WORKLOAD_BASE, "divergence": 1.0, "conservation": None, "edits": 3}
PARAMETER_AXES = {
    "divergence": ([0.5, 1.0, 2.0], "Branch-length multiplier", 1.0),
    "conservation": ([0.25, 0.5, 0.75], "Protected target CDS (%)", 0.01),
    "edits": ([1, 2, 3], "Total edit limit (bulge <= 1 nt)", 1.0),
}

AXES = {**WORKLOAD_AXES, **PARAMETER_AXES}


def allocate(total, weights):
    """Integer largest-remainder allocation, with deterministic ties."""
    denominator = sum(weights)
    quotients = [divmod(total * w, denominator) for w in weights]
    result = [q for q, r in quotients]
    order = sorted(range(len(weights)), key=lambda i: (-quotients[i][1], i))
    for index in order[: total - sum(result)]:
        result[index] += 1
    return result


def protected_layout(gene, fraction):
    """Fixed disjoint slots per exon; only the three protected block lengths vary.

    Shared/wanted-near/wanted slots start at 0/60/80% of each exon.
    Taxon-specific blocks occupy the final ~3%, unchanged at every level.
    The protected type ratio is35:8:4, matching the original biological plan.
    """
    assert 0 < fraction <= 0.75
    exon_lengths = [b - a for a, b in gene.exons]
    budgets = allocate(round(sum(exon_lengths) * fraction), exon_lengths)
    blocks = []
    kinds = (
        ("shared_outside", "wanted"),
        ("clade_conserved", "wanted_near"),
        ("clade_conserved", "wanted"),
    )
    for (start, end), budget in zip(gene.exons, budgets):
        length = end - start
        sizes = allocate(budget, [35, 8, 4])
        begins = [start, start + length * 60 // 100, start + length * 80 // 100]
        limits = [
            start + length * 60 // 100,
            start + length * 80 // 100,
            start + length * 95 // 100,
        ]
        for (kind, clade), begin, limit, size in zip(kinds, begins, limits, sizes):
            assert begin + size <= limit
            if size:
                blocks.append(Block(begin, begin + size, kind, clade))
        taxon_size = round(length * 0.03)
        if taxon_size:
            blocks.append(Block(end - taxon_size, end, "taxon_specific"))
    return make_gene(
        gene.name,
        exon_lengths,
        [b - a for a, b in gene.introns],
        tuple(sorted(blocks, key=lambda b: b.start)),
    )


def config(seed, options):
    cfg = gene_config(seed, options)
    factor = options["divergence"]
    if factor != 1:
        cfg = replace(
            cfg,
            newick=scale_lengths(cfg.newick, factor),
            per_generation=cfg.per_generation * factor,
        )
    if options["conservation"] is not None:
        target = protected_layout(cfg.genes[0], options["conservation"])
        cfg = replace(cfg, genes=(target,) + cfg.genes[1:])
    return cfg


def sequence_digest(payload):
    data = {key: payload[key] for key in ("genes", "guides", "task")}
    return hashlib.sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def generate(path, seed, options):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    cfg = config(seed, options)
    evolved = evolve_all(cfg)
    tips = cfg.groups["wanted"] + cfg.groups["near"] + cfg.groups["far"]
    refs = []
    pool = set()
    origins = {}
    architecture = []
    for number, (gene, result) in enumerate(evolved["genes"].items()):
        for taxon in tips:
            genome = result["genomes"][taxon]
            assert not has_stop(cds_layout(genome)[0])
            sequence = bytes(genome.seq).decode("ascii")
            exons = list(genome.intervals)
            strand = "+" if number % 2 == 0 else "-"
            if strand == "-":
                sequence = revcomp(sequence)
                exons = sorted((len(sequence) - b, len(sequence) - a) for a, b in exons)
            rid = f"{taxon}_{gene}"
            refs.append(
                dict(
                    reference_id=rid,
                    species=taxon,
                    gene=gene,
                    sequence=sequence,
                    transcripts=[
                        dict(
                            transcript_id=rid + "_tx1",
                            strand=strand,
                            exons=exons,
                            cds=exons,
                        )
                    ],
                )
            )
            architecture.append(
                dict(
                    reference_id=rid,
                    bp=len(sequence),
                    exons=len(exons),
                    cds_bp=sum(b - a for a, b in exons),
                    exon_lengths=[b - a for a, b in exons],
                    intron_lengths=[r[0] - l[1] for l, r in zip(exons, exons[1:])],
                )
            )
            if gene == cfg.target_gene and taxon in cfg.groups["wanted"]:
                for site in find_pam_sites(sequence):
                    left, right = min(site["start"], site["pam_start"]), max(
                        site["end"], site["pam_end"]
                    )
                    if any(a <= left and right <= b for a, b in exons):
                        guide = site["sequence"]
                        pool.add(guide)
                        origins.setdefault(guide, []).append(
                            dict(
                                reference_id=rid,
                                strand=site["strand"],
                                pam_start=site["pam_start"],
                                pam_end=site["pam_end"],
                            )
                        )
    ranked = sorted(
        pool, key=lambda s: hashlib.sha256(f"{seed}|guide|{s}".encode()).hexdigest()
    )
    assert len(ranked) >= options["guides"]
    selected = ranked[: options["guides"]]
    payload = dict(
        genes=refs,
        guides=[dict(guide_id=f"g{i+1}", guide_seq=s) for i, s in enumerate(selected)],
        seed=seed,
        settings=options,
        task=dict(
            wanted_species=list(cfg.groups["wanted"]),
            target_gene_ids_by_species={t: [cfg.target_gene] for t in tips},
        ),
        search=dict(
            max_edit_distance=options["edits"],
            max_rna_bulge_nt=1,
            max_dna_bulge_nt=1,
            max_total_bulge_nt=1,
        ),
    )
    target = cfg.genes[0]
    coding_positions = [p for a, b in target.exons for p in range(a, b)]
    result = evolved["genes"][cfg.target_gene]
    pairwise = []
    for a, b in itertools.combinations(tips, 2):
        ga, gb = result["genomes"][a], result["genomes"][b]
        mapped = [
            (ga.posmap[p], gb.posmap[p])
            for p in coding_positions
            if ga.posmap[p] >= 0 and gb.posmap[p] >= 0
        ]
        differences = sum(ga.seq[i] != gb.seq[j] for i, j in mapped)
        pairwise.append(
            dict(
                species_a=a,
                species_b=b,
                compared_ancestral_cds_sites=len(mapped),
                substitutions=differences,
                substitution_divergence=differences / len(mapped),
            )
        )
    protected = sum(
        b.end - b.start
        for b in target.blocks
        if b.kind in ("shared_outside", "clade_conserved")
    )
    diagnostics = dict(
        candidate_pool_size=len(pool),
        ancestor_cds_bp=len(coding_positions),
        protected_ancestor_cds_bp=protected,
        protected_ancestor_cds_fraction=protected / len(coding_positions),
        tree_depth=cfg.depth,
        mean_pairwise_cds_substitution_divergence=sum(
            p["substitution_divergence"] for p in pairwise
        )
        / len(pairwise),
        pairwise_cds_divergence=pairwise,
        sequence_query_digest=sequence_digest(payload),
        actual_gc=sum(r["sequence"].count("G") + r["sequence"].count("C") for r in refs)
        / sum(len(r["sequence"]) for r in refs),
    )
    for name, data in [
        ("input.json", payload),
        ("generator_config.json", cfg.to_json()),
        ("architecture.json", architecture),
        ("guide_origins.json", {s: origins[s] for s in selected}),
        ("diagnostics.json", diagnostics),
        ("evolution_stats.json", {g: r["stats"] for g, r in evolved["genes"].items()}),
    ]:
        (path / name).write_text(json.dumps(data, indent=2) + "\n")
    (path / "tree.nwk").write_text(cfg.newick + "\n")
    return payload


def edit_case(path, baseline, limit):
    """Only the query budget changes. DNA, query IDs and query sequences are copied."""
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    payload = copy.deepcopy(json.loads((baseline / "input.json").read_text()))
    payload["settings"]["edits"] = limit
    payload["search"]["max_edit_distance"] = limit
    assert sequence_digest(payload) == sequence_digest(
        json.loads((baseline / "input.json").read_text())
    )
    (path / "input.json").write_text(json.dumps(payload, indent=2) + "\n")
    for name in (
        "generator_config.json",
        "architecture.json",
        "guide_origins.json",
        "diagnostics.json",
        "evolution_stats.json",
        "tree.nwk",
    ):
        (path / name).write_bytes((baseline / name).read_bytes())
    (path / "dna_source.json").write_text(
        json.dumps(
            dict(
                source=str(baseline / "input.json"),
                sha256=hashlib.sha256(
                    (baseline / "input.json").read_bytes()
                ).hexdigest(),
                sequence_query_digest=sequence_digest(payload),
            ),
            indent=2,
        )
        + "\n"
    )
    return payload


def memberships(options, axes, baseline):
    """A shared baseline contributes to each applicable single-factor sweep."""
    return [
        dict(axis=axis, value=options[axis])
        for axis, (values, *_) in axes.items()
        if options[axis] in values
        and all(options[key] == value for key, value in baseline.items() if key != axis)
    ]


def prepare_simulation(root, seeds=(13, 29, 47)):
    """Generate the seven established sweeps; edit limits reuse baseline DNA."""
    root = Path(root)
    cases = []
    groups = [("workload", WORKLOAD_AXES), ("parameters", PARAMETER_AXES)]
    for group, axes in groups:
        # The two historical groups keep separate baseline runs and repeat protocols.
        settings = [dict(BASE)]
        for axis, (values, *_) in axes.items():
            settings.extend(
                {**BASE, axis: value} for value in values if value != BASE[axis]
            )
        for seed in seeds:
            baseline = root / "cases" / f"{group}_baseline_s{seed}"
            for options in settings:
                changed = next((key for key in axes if options[key] != BASE[key]), None)
                name = (
                    f"{group}_{changed}_{options[changed]:g}_s{seed}"
                    if changed
                    else f"{group}_baseline_s{seed}"
                )
                folder = root / "cases" / name
                if changed == "edits":
                    payload = edit_case(folder, baseline, options["edits"])
                else:
                    payload = generate(folder, seed, options)
                cases.append(
                    dict(
                        name=name,
                        input=f"cases/{name}/input.json",
                        sha256=sha256(folder / "input.json"),
                        seed=seed,
                        group=group,
                        settings=options,
                        memberships=memberships(options, axes, BASE),
                    )
                )
    write_json(root / "cases.json", dict(suite="simulation", cases=cases))
    return root / "cases.json"
