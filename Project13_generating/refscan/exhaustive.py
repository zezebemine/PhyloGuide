"""Independent alignment reference based on enumerating gap placements."""

from itertools import combinations


def _insert_gaps(sequence, gap_columns, length):
    if not gap_columns:
        return sequence
    bases = iter(sequence)
    return "".join("-" if column in gap_columns else next(bases) for column in range(length))


def _alignment_record(guide, target, rna_gaps, dna_gaps, mismatch_count):
    mismatches = []
    gaps = []
    i = j = 0
    for column, (guide_base, target_base) in enumerate(zip(guide, target)):
        next_i = i + (guide_base != "-")
        next_j = j + (target_base != "-")
        if guide_base == "-" or target_base == "-":
            kind = "dna_bulge" if guide_base == "-" else "rna_bulge"
            base = target_base if guide_base == "-" else guide_base
            if gaps and gaps[-1]["type"] == kind and gaps[-1]["alignment_end"] == column:
                gap = gaps[-1]
                gap["sequence"] += base
                gap["length"] += 1
                gap["guide_end"] = next_i
                gap["target_end"] = next_j
                gap["alignment_end"] = column + 1
                gap["is_terminal"] |= column == len(guide) - 1
            else:
                gaps.append({
                    "type": kind,
                    "length": 1,
                    "sequence": base,
                    "guide_start": i,
                    "guide_end": next_i,
                    "target_start": j,
                    "target_end": next_j,
                    "alignment_start": column,
                    "alignment_end": column + 1,
                    "is_terminal": column == 0 or column == len(guide) - 1,
                })
        elif guide_base != target_base:
            mismatches.append({
                "type": "substitution",
                "guide_position": i + 1,
                "target_position": j + 1,
                "guide_base": guide_base,
                "target_base": target_base,
                "substitution": f"{guide_base}>{target_base}",
            })
        i, j = next_i, next_j

    return {
        "guide_alignment": guide,
        "target_alignment": target,
        "mismatch_count": mismatch_count,
        "rna_bulge_nt": rna_gaps,
        "dna_bulge_nt": dna_gaps,
        "edit_distance": mismatch_count + rna_gaps + dna_gaps,
        "mismatch_details": mismatches,
        "gaps": gaps,
    }


def exhaustive_alignments(
    guide_seq,
    target_seq,
    *,
    max_edit_distance=3,
    max_rna_bulge_nt=1,
    max_dna_bulge_nt=1,
    max_total_bulge_nt=1,
):
    """Try every admissible gap placement and compare the full aligned strings."""
    length_difference = len(target_seq) - len(guide_seq)
    gap_limit = min(max_total_bulge_nt, max_edit_distance)
    rna_min = max(0, -length_difference)
    rna_max = min(len(guide_seq), max_rna_bulge_nt)
    for rna_gaps in range(rna_min, rna_max + 1):
        dna_gaps = rna_gaps + length_difference
        gap_count = rna_gaps + dna_gaps
        if dna_gaps > max_dna_bulge_nt or gap_count > gap_limit:
            continue

        alignment_length = len(guide_seq) + dna_gaps
        for gap_columns in combinations(range(alignment_length), gap_count):
            for rna_columns in combinations(gap_columns, rna_gaps):
                target_gap_columns = set(rna_columns)
                guide_gap_columns = set(gap_columns).difference(target_gap_columns)
                guide = _insert_gaps(guide_seq, guide_gap_columns, alignment_length)
                target = _insert_gaps(target_seq, target_gap_columns, alignment_length)
                mismatch_count = sum(
                    a != b and a != "-" and b != "-" for a, b in zip(guide, target)
                )
                if mismatch_count + gap_count <= max_edit_distance:
                    yield _alignment_record(guide, target, rna_gaps, dna_gaps, mismatch_count)
