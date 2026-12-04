
from __future__ import annotations

import json
import random
from dataclasses import dataclass, replace
from pathlib import Path

BLOCK_KINDS = ("clade_conserved", "shared_outside", "taxon_specific", "neutral")


@dataclass(frozen=True)
class Block:

    start: int
    end: int
    kind: str
    clade: str = "wanted"

    def __post_init__(self) -> None:
        if self.kind not in BLOCK_KINDS:
            raise ValueError(f"unknown block kind: {self.kind}")
        if not (0 <= self.start < self.end):
            raise ValueError(f"bad block interval: {self.start}-{self.end}")


@dataclass(frozen=True)
class GeneSpec:

    name: str
    length: int
    exons: tuple[tuple[int, int], ...]
    introns: tuple[tuple[int, int], ...]
    blocks: tuple[Block, ...] = ()


def clade_taxa(cfg: "Config", name: str) -> tuple[str, ...]:
    wanted, near, far = cfg.groups["wanted"], cfg.groups["near"], cfg.groups["far"]
    table = {
        "wanted": wanted,
        "near": near,
        "far": far,
        "wanted_near": wanted + near,
        "all": wanted + near + far,
    }
    if name not in table:
        raise KeyError(f"unknown clade {name!r}; expected one of {sorted(table)}")
    return table[name]


def make_gene(name: str, exon_lengths: list[int], intron_lengths: list[int],
              blocks: tuple[Block, ...] = ()) -> GeneSpec:
    if len(intron_lengths) != len(exon_lengths) - 1:
        raise ValueError("need exactly len(exons)-1 introns")
    if sum(exon_lengths) % 3:
        raise ValueError("coding length must be a multiple of 3")
    exons, introns = [], []
    pos = 0
    for index, length in enumerate(exon_lengths):
        if length <= 0:
            raise ValueError("exon lengths must be positive")
        exons.append((pos, pos + length))
        pos += length
        if index < len(intron_lengths):
            introns.append((pos, pos + intron_lengths[index]))
            pos += intron_lengths[index]
    for block in blocks:
        if not any(start <= block.start and block.end <= end for start, end in exons):
            raise ValueError(f"block {block.start}-{block.end} is not inside one exon")
    ordered = sorted(blocks, key=lambda b: b.start)
    for left, right in zip(ordered, ordered[1:]):
        if left.end > right.start:
            raise ValueError(f"blocks overlap: {left.start}-{left.end} and {right.start}-{right.end}")
    return GeneSpec(name=name, length=pos, exons=tuple(exons), introns=tuple(introns), blocks=blocks)


BLOCK_PLANS = {
    "design": (
        ("clade_conserved", "wanted", 0.20),
        ("shared_outside", "wanted", 0.15),
        ("clade_conserved", "wanted_near", 0.12),
        ("taxon_specific", "wanted", 0.08),
    ),
    "biological": (
        ("shared_outside", "wanted", 0.35),
        ("clade_conserved", "wanted_near", 0.08),
        ("clade_conserved", "wanted", 0.04),
        ("taxon_specific", "wanted", 0.03),
    ),
}
BLOCK_PLAN = BLOCK_PLANS["design"]


def place_blocks(gene: GeneSpec, plan, rng, min_len: int = 100,
                 max_share: float = 0.6, attempts: int = 500) -> GeneSpec:
    coding = sum(end - start for start, end in gene.exons)
    largest = max(end - start for start, end in gene.exons)
    planned = sum(min(max(min_len, int(round(fraction * coding))), int(max_share * largest))
                  for _, _, fraction in plan)
    occupied: list[tuple[int, int]] = []
    blocks: list[Block] = []
    for kind, clade, fraction in plan:
        length = max(min_len, int(round(fraction * coding)))
        length = min(length, int(max_share * largest))
        if length < min_len:
            raise ValueError(f"{kind}: requested block of {length} bp is below min_len")
        for _ in range(attempts):
            start, end = rng.choice(gene.exons)
            room = end - start - length
            if room < 1:
                continue
            block_start = start + rng.randrange(1, room + 1)
            block_end = block_start + length
            if any(block_start < stop and block_end > begin for begin, stop in occupied):
                continue
            blocks.append(Block(block_start, block_end, kind, clade))
            occupied.append((block_start, block_end))
            break
        else:
            raise ValueError(
                f"could not place a {kind} block of {length} bp in {gene.name}: the plan asks for "
                f"{planned} block bp in {coding} bp of coding sequence spread over "
                f"{len(gene.exons)} exons (min_len={min_len}, max_share={max_share:.0%}). "
                "Reduce the block plan, the conservation factor, or min_len"
            )
    return replace(gene, blocks=tuple(sorted(blocks, key=lambda b: b.start)))


def with_block_plan(cfg: "Config", plan_name: str) -> "Config":
    plan = BLOCK_PLANS[plan_name]
    rng = random.Random(f"{cfg.seed}|blocks|{plan_name}")
    genes = []
    for gene in cfg.genes:
        if not gene.blocks:
            genes.append(gene)
            continue
        genes.append(place_blocks(replace(gene, blocks=()), plan, rng))
    return replace(cfg, genes=tuple(genes))


def with_conservation(cfg: "Config", factor: float) -> "Config":
    if factor == 1.0:
        return cfg
    rng = random.Random(f"{cfg.seed}|blocks|{factor}")
    genes = []
    for gene in cfg.genes:
        if not gene.blocks:
            genes.append(gene)
            continue
        coding = sum(end - start for start, end in gene.exons)
        plan = [(block.kind, block.clade, (block.end - block.start) / coding * factor)
                for block in gene.blocks]
        planned = sum(share for _, _, share in plan)
        if planned > 1.0:
            raise ValueError(
                f"{gene.name}: conservation factor {factor:g} asks for {planned:.0%} of the "
                f"{coding} bp coding sequence to be under a block; the blocks cannot fit. "
                f"Use a factor below {1.0 / (planned / factor):.2f} or start from a smaller plan"
            )
        genes.append(place_blocks(replace(gene, blocks=()), plan, rng))
    return replace(cfg, genes=tuple(genes))


@dataclass(frozen=True)
class Config:

    seed: int
    groups: dict[str, tuple[str, ...]]
    newick: str
    genes: tuple[GeneSpec, ...]
    target_gene: str
    scopes: dict[str, tuple[str, ...]]
    gc: float = 0.50
    intron_rate: float = 4.0
    rho_indel: float = 0.02
    min_exon_len: int = 100
    generations: int = 0
    per_generation: float = 0.0
    stop_guard: bool = True
    indel_exons: bool = True
    n_similar_copies: int = 3
    similar_copy_mismatches: tuple[int, ...] = (0, 1, 2)

    @property
    def depth(self) -> float:
        return self.generations * self.per_generation

    def to_json(self) -> dict:
        return {
            "seed": self.seed,
            "groups": {k: list(v) for k, v in self.groups.items()},
            "newick": self.newick,
            "target_gene": self.target_gene,
            "scopes": {k: list(v) for k, v in self.scopes.items()},
            "gc": self.gc,
            "intron_rate": self.intron_rate,
            "rho_indel": self.rho_indel,
            "min_exon_len": self.min_exon_len,
            "depth": self.depth,
            "generations": self.generations,
            "per_generation": self.per_generation,
            "stop_guard": self.stop_guard,
            "indel_exons": self.indel_exons,
            "n_similar_copies": self.n_similar_copies,
            "similar_copy_mismatches": list(self.similar_copy_mismatches),
            "genes": [
                {
                    "name": g.name,
                    "length": g.length,
                    "exons": [list(e) for e in g.exons],
                    "introns": [list(i) for i in g.introns],
                    "blocks": [{"start": b.start, "end": b.end, "kind": b.kind, "clade": b.clade}
                               for b in g.blocks],
                }
                for g in self.genes
            ],
        }


def _uniform_tree(levels: int, per_generation: float, wanted: list[str], near: list[str],
                  far_groups: list[tuple[str, list[str]]]) -> str:
    budget = per_generation

    def children(names: list[str], height: int) -> str:
        if height < 1:
            raise ValueError(f"cannot place {len(names)} leaves in {height} generation(s)")
        if len(names) != 2 ** height:
            raise ValueError(
                f"clade of {len(names)} species cannot fill {height} generations "
                f"(a balanced subtree needs {2 ** height} leaves)")
        if height == 1:
            return ",".join(f"{name}:{budget:.4f}" for name in names)
        middle = len(names) // 2
        return (f"({children(names[:middle], height - 1)}):{budget:.4f},"
                f"({children(names[middle:], height - 1)}):{budget:.4f}")

    def node(names: list[str], height: int, label: str) -> str:
        return f"({children(names, height)}){label}"

    wanted_node = node(wanted, levels - 2, "wanted")
    near_node = node(near, levels - 2, "near")
    wanted_near_node = f"({wanted_node}:{budget:.4f},{near_node}:{budget:.4f})wanted_near"
    parts = [f"{wanted_near_node}:{budget:.4f}"]
    for label, names in far_groups:
        parts.append(f"{node(names, levels - 1, label)}:{budget:.4f}")
    return "(" + ",".join(parts) + ")root;"


def default_v0(seed: int = 13) -> Config:
    wanted = [f"t{i:02d}" for i in range(0, 2)]
    near = [f"t{i:02d}" for i in range(2, 4)]
    far = [f"t{i:02d}" for i in range(4, 8)]
    generations, per_generation = 3, 0.02
    newick = _uniform_tree(generations, per_generation, wanted, near, [("far", far)])
    target = place_blocks(
        make_gene("GENE", exon_lengths=[400, 449, 150], intron_lengths=[250, 250]),
        BLOCK_PLAN,
        random.Random(f"{seed}|blocks|GENE"),
    )
    bg1 = make_gene("BG1", exon_lengths=[200, 299, 200], intron_lengths=[150, 150])
    bg2 = make_gene("BG2", exon_lengths=[200, 299, 200], intron_lengths=[150, 150])
    return Config(
        seed=seed,
        groups={"wanted": tuple(wanted), "near": tuple(near), "far": tuple(far)},
        newick=newick,
        genes=(target, bg1, bg2),
        target_gene="GENE",
        scopes={
            "wanted": tuple(wanted),
            "wanted_near": tuple(wanted + near),
            "single": (wanted[0],),
        },
        generations=generations,
        per_generation=per_generation,
    )


def default_v1(seed: int = 13) -> Config:
    wanted = [f"t{i:02d}" for i in range(0, 4)]
    near = [f"t{i:02d}" for i in range(4, 8)]
    far = [f"t{i:02d}" for i in range(8, 16)]
    generations, per_generation = 4, 0.03
    newick = _uniform_tree(generations, per_generation, wanted, near, [("far", far)])
    target = place_blocks(
        make_gene("GENE", exon_lengths=[1200, 1350, 450], intron_lengths=[400, 500]),
        BLOCK_PLAN,
        random.Random(f"{seed}|blocks|GENE"),
    )
    bg1 = make_gene("BG1", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    bg2 = make_gene("BG2", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    return Config(
        seed=seed,
        groups={"wanted": tuple(wanted), "near": tuple(near), "far": tuple(far)},
        newick=newick,
        genes=(target, bg1, bg2),
        target_gene="GENE",
        scopes={
            "wanted": tuple(wanted),
            "wanted_near": tuple(wanted + near),
            "single": (wanted[0],),
        },
        generations=generations,
        per_generation=per_generation,
    )


def default_v2(seed: int = 13) -> Config:
    wanted = [f"t{i:02d}" for i in range(0, 4)]
    near = [f"t{i:02d}" for i in range(4, 8)]
    far_a = [f"t{i:02d}" for i in range(8, 16)]
    far_b = [f"t{i:02d}" for i in range(16, 24)]
    far_c = [f"t{i:02d}" for i in range(24, 32)]
    generations, per_generation = 4, 0.03
    newick = _uniform_tree(generations, per_generation, wanted, near,
                           [("far_a", far_a), ("far_b", far_b), ("far_c", far_c)])
    far = far_a + far_b + far_c
    target = place_blocks(
        make_gene("GENE", exon_lengths=[1200, 1350, 450], intron_lengths=[400, 500]),
        BLOCK_PLAN,
        random.Random(f"{seed}|blocks|GENE"),
    )
    bg1 = make_gene("BG1", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    bg2 = make_gene("BG2", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    return Config(
        seed=seed,
        groups={"wanted": tuple(wanted), "near": tuple(near), "far": tuple(far)},
        newick=newick,
        genes=(target, bg1, bg2),
        target_gene="GENE",
        scopes={
            "wanted": tuple(wanted),
            "wanted_near": tuple(wanted + near),
            "single": (wanted[0],),
        },
        generations=generations,
        per_generation=per_generation,
    )


def default_v3(seed: int = 13) -> Config:
    from dataclasses import replace as _replace

    return _replace(default_v1(seed), n_similar_copies=30)


PRESETS = {"v0": default_v0, "v1": default_v1, "v2": default_v2, "v3": default_v3}


def save_config(config: Config, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(config.to_json(), indent=2) + "\n", encoding="utf-8", newline="\n")
