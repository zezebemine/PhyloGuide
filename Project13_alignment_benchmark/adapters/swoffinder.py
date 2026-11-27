"""Read unmodified SWOffinder CSV, keeping coordinates in the original reference."""

from collections import Counter
import csv
import json
import resource
import shutil
import subprocess
import sys
import time
from ..utils import digest_rows
from .normalize import alignment_key, revcomp


def parse_swoffinder(files, guides, references, params):
    """SW EndPosition is the forward-reference exclusive end of guide+PAM.

    Both aligned strings are oriented like the original guide, including on '-'.
    The last three aligned columns are the exact PAM when allowPamEdits=false.
    Never realign or rescue an external tool's reported alignment.
    """
    query_ids = {sequence + "NGG": guide_id for guide_id, sequence in guides.items()}
    records, counts, rejected = [], Counter(), Counter()
    for path in files:
        query = path.stem.removeprefix("hits_")
        guide_id = query_ids[query]
        guide = guides[guide_id]
        with path.open() as handle:
            for row in csv.DictReader(handle):
                counts["raw_rows"] += 1
                reference = references[row["Chromosome"]]
                strand, right = row["Strand"], int(row["EndPosition"])
                aligned_query, aligned_text = (
                    row["AlignedTarget"].upper(),
                    row["AlignedText"].upper(),
                )
                if (
                    len(aligned_query) != len(aligned_text)
                    or aligned_query[-3:] != "NGG"
                ):
                    raise ValueError(
                        "Unexpected SWOffinder PAM/alignment representation"
                    )
                if "-" in aligned_text[-3:] or aligned_text[-2:] != "GG":
                    rejected["invalid_pam"] += 1
                    continue
                qseq, sseq = aligned_query[:-3], aligned_text[:-3]
                if qseq.replace("-", "") != guide:
                    raise ValueError("SWOffinder query does not cover the full guide")
                left = right - len(aligned_text.replace("-", ""))
                if left < 0 or right > len(reference["sequence"]):
                    raise ValueError("SWOffinder coordinates outside reference")
                expected = reference["sequence"][left:right]
                if strand == "-":
                    expected = revcomp(expected)
                if expected != aligned_text.replace("-", ""):
                    raise ValueError(
                        "SWOffinder subject alignment disagrees with source DNA"
                    )
                rna, dna = sseq.count("-"), qseq.count("-")
                mismatch = sum(
                    a != b for a, b in zip(qseq, sseq) if a != "-" and b != "-"
                )
                if mismatch != int(row["#Mismatches"]) or rna + dna != int(
                    row["#Bulges"]
                ):
                    raise ValueError(
                        "SWOffinder difference counts disagree with strings"
                    )
                if int(row["#Edit"]) != mismatch + rna + dna:
                    counts["dp_lower_bound_differs_from_returned_alignment"] += 1
                if (
                    rna > params["max_rna_bulge_nt"]
                    or dna > params["max_dna_bulge_nt"]
                    or rna + dna > params["max_total_bulge_nt"]
                    or mismatch + rna + dna > params["max_edit_distance"]
                ):
                    rejected["edit_or_bulge_limit"] += 1
                    continue
                if strand == "+":
                    pam_start, pam_end, start, end = right - 3, right, left, right - 3
                elif strand == "-":
                    pam_start, pam_end, start, end = left, left + 3, left + 3, right
                else:
                    raise ValueError(f"Unexpected strand: {strand}")
                # Production searching only indexes PAMs with 20nt flanking space.
                if (strand == "+" and pam_start < 20) or (
                    strand == "-" and pam_end + 20 > len(reference["sequence"])
                ):
                    rejected["outside_indexed_20nt_domain"] += 1
                    continue
                kind = "rna" if rna else "dna" if dna else "gap_free"
                counts["accepted_" + kind] += 1
                records.append(
                    {
                        "site": [
                            guide_id,
                            reference["reference_id"],
                            strand,
                            pam_start,
                            pam_end,
                        ],
                        "start": start,
                        "end": end,
                        "guide_alignment": qseq,
                        "target_alignment": sseq,
                        "mismatch_count": mismatch,
                        "rna_nt": rna,
                        "dna_nt": dna,
                        "kind": kind,
                    }
                )
    unique = list({alignment_key(row): row for row in records}.values())
    return unique, {
        **dict(counts),
        "accepted_unique_alignments": len(unique),
        "rejected_rows": sum(rejected.values()),
        "rejections": dict(rejected),
    }


def run_sw(payload, prepared, work, tool, java):
    work.mkdir(parents=True, exist_ok=True)
    # This copies the common already-prepared input, not SW preprocessing.
    # The official tool's first FASTA split remains inside the timed JVM run.
    shutil.copyfile(prepared / "references.fasta", work / "references.fasta")
    guides = json.loads((prepared / "guides.json").read_text())
    references = {f"R{i}": gene for i, gene in enumerate(payload["genes"])}
    (work / "guides.txt").write_text(
        "".join(sequence + "NGG\n" for sequence in guides.values())
    )
    k, b = (
        payload["search"]["max_edit_distance"],
        payload["search"]["max_total_bulge_nt"],
    )
    command = [
        java,
        "-XX:ActiveProcessorCount=1",
        "-cp",
        str(tool / "bin"),
        "SmithWatermanOffTarget.SmithWatermanOffTargetSearchAlign",
        "--genome",
        str(work / "references.fasta"),
        "--sgrnas",
        str(work / "guides.txt"),
        "--output",
        str(work / "hits_"),
        "--pam",
        "NGG",
        "--maxE",
        str(k),
        "--maxM",
        str(k),
        "--maxMB",
        str(max(0, k - 1)),
        "--maxB",
        str(b),
        "--threads",
        "1",
        "--bestWindow",
        "false",
        "--allowPamEdits",
        "false",
        "--dpWindowSize",
        "10000",
    ]
    start = time.perf_counter()
    with (
        (work / "java_stdout.txt").open("w") as out,
        (work / "java_stderr.txt").open("w") as err,
    ):
        subprocess.run(command, check=True, stdout=out, stderr=err)
    queried = time.perf_counter()
    files = sorted(work.glob("hits_*.csv"))
    if len(files) != len(guides):
        raise ValueError("SWOffinder did not produce one CSV for every guide")
    if (work / "java_stderr.txt").read_text().strip():
        raise ValueError(
            "SWOffinder reported an error/warning; inspect java_stderr.txt"
        )
    records, raw = parse_swoffinder(files, guides, references, payload["search"])
    parsed = time.perf_counter()
    scale = 1024**2 if sys.platform == "darwin" else 1024
    result = {
        "method": "swoffinder",
        "build_seconds": 0.0,
        "native_query_seconds": queried - start,
        "postprocess_seconds": parsed - queried,
        "query_seconds": parsed - start,
        "total_seconds": parsed - start,
        "worker_peak_rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        / scale,
        "native_child_peak_rss_mib": resource.getrusage(
            resource.RUSAGE_CHILDREN
        ).ru_maxrss
        / scale,
        "index_disk_bytes": None,
        "native_full_hits_digest": None,
        "raw": raw,
        "commands": [command],
        "records": records,
    }
    (work / "measurement.done").write_text("done\n")
    result["records_digest"] = digest_rows(records)
    return result
