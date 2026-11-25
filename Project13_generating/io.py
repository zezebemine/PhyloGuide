"""TSV / FASTA helpers shared by the generator and the reference scan.

中文说明：生成器与穷举扫描共用的文件读写工具（TSV / FASTA）。
"""

from __future__ import annotations

import csv
from pathlib import Path

from .records import Exon


def write_table(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def read_table(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_fasta(path: Path, exons: list[Exon]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="\n", encoding="utf-8") as handle:
        for exon in sorted(exons, key=lambda e: (e.gene, e.taxon, e.index)):
            identifier = f"{exon.taxon}_{exon.gene}_e{exon.index}"
            handle.write(
                f">reference_id={identifier};taxon={exon.taxon};gene={exon.gene};"
                f"exon={exon.index};cds_start={exon.cds_start}\n"
            )
            for offset in range(0, len(exon.sequence), 60):
                handle.write(exon.sequence[offset:offset + 60] + "\n")


def read_fasta(path: Path) -> list[Exon]:
    exons: list[Exon] = []
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        fields = dict(part.split("=", 1) for part in header.split(";"))
        exons.append(Exon(
            taxon=fields["taxon"],
            gene=fields["gene"],
            index=int(fields["exon"]),
            cds_start=int(fields["cds_start"]),
            sequence="".join(chunks).upper(),
        ))

    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    flush()
    return exons
