"""Prepare controlled supplemental cases for the assignment's alignment figure."""

from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from .adapters.normalize import site_key
from .config import DATA_ROOT
from .simulation import BASE, WORKLOAD_BASE, generate
from .utils import read_json, sha256, write_json


def scope_of(gene, task):
    species = gene["species"]
    wanted = set(task["wanted_species"])
    target = gene["gene"] in task["target_gene_ids_by_species"].get(species, ())
    return target and species in wanted, not target, species not in wanted


def guide_burden(payload, records):
    """Count distinct non-target hits for each query in the frozen reference."""
    genes = {gene["reference_id"]: gene for gene in payload["genes"]}
    burden = defaultdict(set)
    for record in records:
        site = site_key(record)
        is_target, _, _ = scope_of(genes[site[1]], payload["task"])
        if not is_target:
            burden[site[0]].add(site)
    return {guide["guide_id"]: len(burden[guide["guide_id"]]) for guide in payload["guides"]}


def scoped_metrics(payload, reference, predicted):
    """Score target-site sensitivity and guide-level off-target risk classification."""
    genes = {gene["reference_id"]: gene for gene in payload["genes"]}
    guide_ids = {guide["guide_id"] for guide in payload["guides"]}

    def groups(rows):
        classes = (set(), set(), set())
        off_sites = set()
        for site in {site_key(row) for row in rows}:
            target, other_gene, other_taxon = scope_of(genes[site[1]], payload["task"])
            if target:
                classes[0].add(site)
            else:
                off_sites.add(site)
            if other_gene:
                classes[1].add(site[0])
            if other_taxon:
                classes[2].add(site[0])
        return (*classes, off_sites)

    def specificity(actual_risk, predicted_risk):
        negatives = guide_ids - actual_risk
        return len(negatives - predicted_risk) / len(negatives) if negatives else None

    target, other_gene, other_taxon, off_sites = groups(reference)
    found_target, found_gene, found_taxon, _ = groups(predicted)
    return {
        "target_site_recall": len(target & found_target) / len(target) if target else None,
        "other_gene_specificity": specificity(other_gene, found_gene),
        "other_taxon_specificity": specificity(other_taxon, found_taxon),
        "reference_off_target_hits": len(off_sites),
    }


def prepare(root, seeds, base_data):
    """Keep query count fixed within each supplemental factor."""
    from .worker import run_native

    root = Path(root)
    baselines = {
        case["seed"]: case for case in read_json(base_data / "cases.json")["cases"]
        if case["group"] == "workload"
        and all(case["settings"][key] == value for key, value in {**WORKLOAD_BASE, "span": 3000}.items())
    }
    cases = []

    def save(axis, level, seed, payload):
        name = f"{axis}_{level}_s{seed}"
        path = root / "cases" / name / "input.json"
        write_json(path, payload)
        cases.append({
            "name": name, "input": str(path.relative_to(root)), "sha256": sha256(path),
            "seed": seed, "group": "guidance", "settings": payload["settings"],
            "memberships": [{"axis": axis, "value": level}],
        })

    for seed in seeds:
        if seed not in baselines:
            raise ValueError(f"Missing frozen 3-kb workload for seed {seed}")
        source = base_data / baselines[seed]["input"]
        if sha256(source) != baselines[seed]["sha256"]:
            raise ValueError(f"Frozen input changed: {source}")
        base = read_json(source)
        with TemporaryDirectory(prefix="project13-guidance-reference-") as directory:
            gold = run_native(base, "exhaustive", Path(directory))["records"]
        burden = guide_burden(base, gold)
        by_burden = sorted(base["guides"], key=lambda guide: (burden[guide["guide_id"]], guide["guide_id"]))
        for level, start in enumerate((0, 8, 16), 1):
            guides = by_burden[start:start + 8]
            count = sum(burden[guide["guide_id"]] for guide in guides)
            save("off_target_hits", level, seed, {**base, "guides": guides,
                 "settings": {**base["settings"], "guides": 8, "reference_off_target_hits": count}})

        for limit in (1, 2, 3):
            save("mismatches", limit, seed, {**base,
                 "settings": {**base["settings"], "edits": limit},
                 "search": {"max_edit_distance": limit, "max_rna_bulge_nt": 0,
                            "max_dna_bulge_nt": 0, "max_total_bulge_nt": 0}})

        fixed = {gene["reference_id"]: gene for gene in base["genes"] if gene["gene"] == "GENE"}
        for level, gc in enumerate((0.30, 0.45, 0.60), 1):
            options = {**BASE, "span": 3000, "gc": gc, "rho_indel": 0}
            with TemporaryDirectory(prefix="project13-guidance-simulation-") as directory:
                generated = generate(Path(directory), seed, options)
            mixed = [fixed.get(gene["reference_id"], gene) for gene in generated["genes"]]
            save("pam_density", level, seed, {**base, "genes": mixed, "settings": options})
    manifest = root / "cases.json"
    write_json(manifest, {"suite": "simulation", "cases": cases})
    return manifest


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA_ROOT / "guidance")
    parser.add_argument("--base-data", type=Path, default=DATA_ROOT / "simulation")
    parser.add_argument("--seeds", type=int, nargs="+", default=[13, 29, 47])
    args = parser.parse_args()
    print(prepare(args.data / "simulation", args.seeds, args.base_data))


if __name__ == "__main__":
    main()
