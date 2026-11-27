"""Run fixed BLAST short-query settings and normalize its own reported hits."""

import json
from pathlib import Path
import resource
import subprocess
import sys
import time
from .normalize import parse_blast
from ..utils import digest_rows

BLAST_OPTIONS = [
    "-task",
    "blastn-short",
    "-word_size",
    "7",
    "-reward",
    "1",
    "-penalty",
    "-3",
    "-gapopen",
    "5",
    "-gapextend",
    "2",
    "-dust",
    "no",
    "-soft_masking",
    "false",
    "-evalue",
    "1000",
    "-strand",
    "both",
    "-num_threads",
    "1",
]
OUTFMT = "6 qseqid sseqid qstart qend sstart send qseq sseq evalue bitscore"


def run_blast(payload, prepared, work, blast_bin):
    start = time.perf_counter()
    db = work / "reference_db"
    build = [
        str(blast_bin / "makeblastdb"),
        "-in",
        str(prepared / "references.fasta"),
        "-dbtype",
        "nucl",
        "-parse_seqids",
        "-blastdb_version",
        "4",
        "-out",
        str(db),
    ]
    subprocess.run(build, check=True, capture_output=True, text=True)
    built = time.perf_counter()
    search = [
        str(blast_bin / "blastn"),
        *BLAST_OPTIONS,
        "-db",
        str(db),
        "-query",
        str(prepared / "guides.fasta"),
        "-max_target_seqs",
        str(len(payload["genes"])),
        "-outfmt",
        OUTFMT,
        "-out",
        str(work / "blast.tsv"),
    ]
    subprocess.run(search, check=True, capture_output=True, text=True)
    queried = time.perf_counter()
    guides = json.loads((prepared / "guides.json").read_text())
    refs = {f"R{i}": gene for i, gene in enumerate(payload["genes"])}
    with (work / "blast.tsv").open() as handle:
        records, raw = parse_blast(handle, guides, refs, payload["search"])
    parsed = time.perf_counter()
    scale = 1024**2 if sys.platform == "darwin" else 1024
    worker_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale
    child_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / scale
    (work / "measurement.done").write_text("done\n")
    return dict(
        method="blast",
        build_seconds=built - start,
        native_query_seconds=queried - built,
        postprocess_seconds=parsed - queried,
        query_seconds=parsed - built,
        total_seconds=parsed - start,
        worker_peak_rss_mib=worker_rss,
        native_child_peak_rss_mib=child_rss,
        index_disk_bytes=sum(p.stat().st_size for p in work.glob("reference_db.*")),
        native_full_hits_digest=None,
        records_digest=digest_rows(records),
        raw=raw,
        commands=[build, search],
        records=records,
    )
