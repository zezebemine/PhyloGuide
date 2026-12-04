"""Normalize native hits and BLAST HSPs to PAM sites and explicit alignments."""

from collections import Counter

COMPLEMENT = str.maketrans("ACGTN-", "TGCAN-")


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def site_key(record):
    return tuple(record["site"])


def alignment_key(record):
    return (
        *site_key(record),
        record["start"],
        record["end"],
        record["guide_alignment"],
        record["target_alignment"],
    )


def native_records(bundle):
    records = []
    for hit in bundle["hits"]:
        rna, dna = hit["rna_bulge_nt"], hit["dna_bulge_nt"]
        records.append(
            {
                "site": [
                    hit["guide_id"],
                    hit["reference_id"],
                    hit["strand"],
                    hit["pam_start"],
                    hit["pam_end"],
                ],
                "start": hit["start"],
                "end": hit["end"],
                "guide_alignment": hit["guide_alignment"],
                "target_alignment": hit["target_alignment"],
                "mismatch_count": hit["mismatch_count"],
                "rna_nt": rna,
                "dna_nt": dna,
                "kind": "rna" if rna else "dna" if dna else "gap_free",
            }
        )
    return records


def parse_blast(lines, guides, references, params):
    """Accept only BLAST's own full-query, PAM-anchored, in-budget alignments.

    No rescue extension, padding of clipped queries, or realignment is done.
    BLAST coordinates are 1-based inclusive; output coordinates are 0-based half-open.
    """
    records, rejected, raw = [], Counter(), 0
    for line in lines:
        if not line.strip():
            continue
        raw += 1
        qid, rid, qs, qe, ss, se, qseq, sseq, evalue, bitscore = line.rstrip().split(
            "\t"
        )
        rid = rid.removeprefix("lcl|")
        guide, reference = guides[qid], references[rid]
        qs, qe, ss, se = map(int, (qs, qe, ss, se))
        qseq, sseq = qseq.upper(), sseq.upper()
        if qs > qe:
            qs, qe, ss, se = qe, qs, se, ss
            qseq, sseq = revcomp(qseq), revcomp(sseq)
        if qs != 1 or qe != len(guide):
            rejected["partial_query"] += 1
            continue
        if qseq.replace("-", "") != guide or len(qseq) != len(sseq):
            raise ValueError(
                "BLAST query sequence does not agree with coordinates/input"
            )
        rna, dna = sseq.count("-"), qseq.count("-")
        mismatch = sum(a != b for a, b in zip(qseq, sseq) if a != "-" and b != "-")
        if (
            rna > params["max_rna_bulge_nt"]
            or dna > params["max_dna_bulge_nt"]
            or rna + dna > params["max_total_bulge_nt"]
            or rna + dna + mismatch > params["max_edit_distance"]
        ):
            rejected["edit_or_bulge_limit"] += 1
            continue
        start, end = min(ss, se) - 1, max(ss, se)
        strand = "+" if ss <= se else "-"
        pam_start = end if strand == "+" else start - 3
        pam_end = pam_start + 3
        if pam_start < 0 or pam_end > len(reference["sequence"]):
            rejected["pam_outside_reference"] += 1
            continue
        pam = reference["sequence"][pam_start:pam_end]
        if strand == "-":
            pam = revcomp(pam)
        if len(pam) != 3 or pam[1:] != "GG":
            rejected["not_ngg"] += 1
            continue
        # Match the production index's complete-20nt-PAM domain even for 19nt HSPs.
        if (strand == "+" and pam_start < 20) or (
            strand == "-" and pam_end + 20 > len(reference["sequence"])
        ):
            rejected["outside_indexed_20nt_domain"] += 1
            continue
        target = reference["sequence"][start:end]
        if strand == "-":
            target = revcomp(target)
        if target != sseq.replace("-", ""):
            raise ValueError(
                "BLAST subject sequence does not agree with reference coordinates"
            )
        records.append(
            {
                "site": [qid, reference["reference_id"], strand, pam_start, pam_end],
                "start": start,
                "end": end,
                "guide_alignment": qseq,
                "target_alignment": sseq,
                "mismatch_count": mismatch,
                "rna_nt": rna,
                "dna_nt": dna,
                "kind": "rna" if rna else "dna" if dna else "gap_free",
            }
        )
    # HSPs may be duplicates. Matching statistics operate on sets, not row counts.
    records = list({alignment_key(row): row for row in records}.values())
    return records, {
        "raw_hsps": raw,
        "accepted_unique_alignments": len(records),
        "rejections": dict(rejected),
        "rejected_hsps": sum(rejected.values()),
    }


def compare_records(predicted, reference):
    psites, rsites = {site_key(r) for r in predicted}, {site_key(r) for r in reference}
    paligns, raligns = {alignment_key(r) for r in predicted}, {
        alignment_key(r) for r in reference
    }
    tp, fp, fn = len(psites & rsites), len(psites - rsites), len(rsites - psites)
    result = {
        "tp_sites": tp,
        "fp_sites": fp,
        "fn_sites": fn,
        "reference_sites": len(rsites),
        "predicted_sites": len(psites),
        "site_recall": tp / len(rsites) if rsites else None,
        "site_precision": tp / len(psites) if psites else None,
        "reference_alignments": len(raligns),
        "predicted_alignments": len(paligns),
        "alignment_recall": len(paligns & raligns) / len(raligns) if raligns else None,
        "alignment_precision": (
            len(paligns & raligns) / len(paligns) if paligns else None
        ),
    }
    gap_free_sites = {site_key(r) for r in reference if r["kind"] == "gap_free"}
    for kind in ("gap_free", "rna", "dna"):
        rk = {site_key(r) for r in reference if r["kind"] == kind}
        pk = {site_key(r) for r in predicted if r["kind"] == kind}
        result[f"{kind}_reference_sites"] = len(rk)
        result[f"{kind}_tp_sites"] = len(rk & pk)
        result[f"{kind}_site_recall"] = len(rk & pk) / len(rk) if rk else None
        if kind != "gap_free":
            only = rk - gap_free_sites
            result[f"{kind}_only_reference_sites"] = len(only)
            result[f"{kind}_only_tp_sites"] = len(only & psites)
            result[f"{kind}_only_site_recall"] = (
                len(only & psites) / len(only) if only else None
            )
    return result
