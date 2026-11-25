"""Independent re-implementation of scan + labels, compared against out/v0.

This module deliberately does not import Project13_generating.refscan.scan or Project13_generating.refscan.label: it re-implements
the rule from the written definition, so a bug in the pipeline is caught rather
than reproduced.
"""

import collections
import csv
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "out" / "v0"


def read_fasta(path: Path) -> dict[tuple[str, str], list[str]]:
    genes: dict[tuple[str, str], list[str]] = {}
    current = None
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line.startswith(">"):
            fields = dict(part.split("=", 1) for part in line[1:].split(";"))
            current = (fields["taxon"], fields["gene"])
            genes.setdefault(current, []).append([])
        elif line:
            genes[current][-1].append(line)
    return {key: ["".join(chunk) for chunk in chunks] for key, chunks in genes.items()}


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def enumerate_sites(genes):
    sites = []
    for (taxon, gene), exons in genes.items():
        offset = 0
        for index, seq in enumerate(exons):
            length = len(seq)
            for pos in range(length):
                if pos + 23 <= length and seq[pos + 21:pos + 23] == "GG":
                    sites.append((seq[pos:pos + 20], taxon, gene, "+", index + 1, offset + pos))
                if pos + 23 <= length and seq[pos:pos + 2] == "CC":
                    sites.append((revcomp(seq[pos + 3:pos + 23]), taxon, gene, "-", index + 1, offset + pos))
            offset += length
    return sites


def distal(candidate: str, other: str):
    if candidate[-12:] != other[-12:]:
        return None
    return sum(a != b for a, b in zip(candidate[:8], other[:8]))


@unittest.skipUnless((DATA / "truth.tsv").exists() or (DATA / "wanted" / "truth.tsv").exists(),
                     "dataset not generated")
class IndependentLabelTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads((DATA / "config.json").read_text(encoding="utf-8"))
        self.genes = read_fasta(DATA / "sequences.fasta")
        self.sites = enumerate_sites(self.genes)
        self.target = self.config["target_gene"]
        self.scope = set(self.config["scopes"]["wanted"])

    def test_site_count_matches_pipeline(self):
        with (DATA / "sites.tsv").open(encoding="utf-8") as handle:
            reported = sum(1 for _ in handle) - 1
        self.assertEqual(len(self.sites), reported)

    def test_labels_match(self):
        candidates = sorted({s[0] for s in self.sites if s[2] == self.target})
        buckets = collections.defaultdict(list)
        for site in self.sites:
            buckets[site[0][-12:]].append(site)
        with (DATA / "wanted" / "truth.tsv").open(newline="", encoding="utf-8") as handle:
            rows = {row["spacer"]: row for row in csv.DictReader(handle, delimiter="\t")}
        for candidate in candidates:
            related = [(s, distal(candidate, s[0])) for s in buckets.get(candidate[-12:], [])]
            related = [(s, d) for s, d in related if d is not None and d <= 2]
            exact = {s[1] for s, d in related if d == 0 and s[2] == self.target and s[1] in self.scope}
            outside = {s[1] for s, d in related if d == 0 and s[2] == self.target and s[1] not in self.scope}
            other = {s[2] for s, d in related if d == 0 and s[2] != self.target}
            positive = 1 if (len(exact) == len(self.scope) and not outside and not other) else 0
            row = rows[candidate]
            self.assertEqual(len(exact), int(row["n_scope_exact"]), candidate)
            self.assertEqual(len(outside), int(row["n_out_scope_taxa_d0"]), candidate)
            self.assertEqual(len(other), int(row["n_other_gene_d0"]), candidate)
            self.assertEqual(positive, int(row["positive_d0"]), candidate)


if __name__ == "__main__":
    unittest.main()
