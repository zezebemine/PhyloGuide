"""Run each search method in a fresh process."""

import argparse
from pathlib import Path
import resource
import sys
import time

from Project13_generating.refscan.exhaustive import exhaustive_alignments
from Project13_searching import CandidateSearcher
from .adapters.blast import run_blast
from .adapters.normalize import native_records
from .adapters.swoffinder import run_sw
from .utils import digest_rows, read_json, write_json


def run_native(payload, method, work):
    """Compare indexed search with the generator's independent alignment reference."""
    started = time.perf_counter()
    searcher = CandidateSearcher(
        **payload["search"], use_seed_filter=method == "indexed"
    )
    searcher.build(
        payload["genes"],
        payload["task"]["wanted_species"],
        payload["task"]["target_gene_ids_by_species"],
    )
    if payload["settings"].get("guide_selection") == "production":
        if searcher.candidates != payload["guides"]:
            raise ValueError("Frozen guides differ from the full production candidate list")
    else:
        available = {guide["guide_seq"] for guide in searcher.candidates}
        if not all(guide["guide_seq"] in available for guide in payload["guides"]):
            raise ValueError("Frozen guide batch is not present in target-derived candidates")
        searcher.candidates = [dict(guide) for guide in payload["guides"]]
    built = time.perf_counter()
    if method == "exhaustive":
        bundle = searcher.search(alignment_verifier=exhaustive_alignments)
    else:
        bundle = searcher.search()
    queried = time.perf_counter()
    records = native_records(bundle)
    parsed = time.perf_counter()
    scale = 1024**2 if sys.platform == "darwin" else 1024
    worker_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale
    (work / "measurement.done").write_text("done\n")
    return dict(
        method=method,
        build_seconds=built - started,
        native_query_seconds=queried - built,
        postprocess_seconds=parsed - queried,
        query_seconds=parsed - built,
        total_seconds=parsed - started,
        worker_peak_rss_mib=worker_rss,
        native_child_peak_rss_mib=0.0,
        index_disk_bytes=None,
        raw={},
        commands=[],
        records=records,
        records_digest=digest_rows(records),
        native_full_hits_digest=digest_rows(bundle["hits"]),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("input", "prepared", "work", "method", "tool", "java", "blast-bin"):
        parser.add_argument("--" + option, required=True)
    args = parser.parse_args()
    payload = read_json(args.input)
    prepared, work = Path(args.prepared), Path(args.work)
    if args.method == "swoffinder":
        result = run_sw(payload, prepared, work, Path(args.tool), args.java)
    elif args.method == "blast":
        result = run_blast(payload, prepared, work, Path(args.blast_bin))
    else:
        result = run_native(payload, args.method, work)
    write_json(work / "result.json", result)


if __name__ == "__main__":
    main()
