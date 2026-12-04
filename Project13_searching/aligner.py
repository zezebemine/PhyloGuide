"""Find indexed CRISPR target sites and align guides with optional bulges."""

from .candidate_builder import annotate_region, get_context_extension


def iter_site_locations(pam_20nt_index):
    """Yield ``(sequence_key, occurrence_number)`` for every indexed site."""
    for sequence_key, occurrences in pam_20nt_index.items():
        for number in range(len(occurrences)):
            yield sequence_key, number


def get_short_segment_regions(max_edit_distance):
    """Split a 20 nt guide into k + 1 regions for an edit limit of k."""
    if max_edit_distance >= 20:
        return []
    part_count = max_edit_distance + 1
    return [(number * 20 // part_count, (number + 1) * 20 // part_count) for number in range(part_count)]


def build_short_segment_index(pam_20nt_index, regions, rna_limit, dna_limit):
    """Build the short segment index with locations in the 20-nt PAM index."""
    short_segment_index = {}
    for location in iter_site_locations(pam_20nt_index):
        sequence_key, number = location
        context = pam_20nt_index[sequence_key][number]["context_sequence"]
        for part_number, (guide_start, guide_end) in enumerate(regions):
            length = guide_end - guide_start
            baseline = len(context) - 20 + guide_start
            first = max(0, baseline - dna_limit)
            last = min(len(context) - length, baseline + rna_limit)
            for start in range(first, last + 1):
                key = (part_number, context[start : start + length])
                short_segment_index.setdefault(key, set()).add(location)
    return short_segment_index


def find_short_segment_candidates(guide_seq, regions, short_segment_index):
    """Yield each site found through the short segment index once."""
    previous_groups = []
    for part_number, (start, end) in enumerate(regions):
        key = (part_number, guide_seq[start:end])
        group = short_segment_index.get(key, ())
        for location in sorted(group):
            if not any(location in previous_group for previous_group in previous_groups):
                yield location
        previous_groups.append(group)


def make_difference_record(mismatches, gap_steps, guide_length):
    """Build one output record from mismatch and gap alignment steps."""
    gaps = []
    rna_gaps = 0
    dna_gaps = 0
    for step in gap_steps:
        is_rna = step["type"] == "rna_bulge"
        rna_gaps += int(is_rna)
        dna_gaps += int(not is_rna)
        guide_end = step["guide_start"] + int(is_rna)
        target_end = step["target_start"] + int(not is_rna)

        if gaps and gaps[-1]["type"] == step["type"] and gaps[-1]["alignment_end"] == step["alignment_start"]:
            gap = gaps[-1]
            gap["length"] += 1
            gap["sequence"] += step["sequence"]
            gap["guide_end"] = guide_end
            gap["target_end"] = target_end
            gap["alignment_end"] += 1
        else:
            gaps.append(
                {
                    "type": step["type"],
                    "length": 1,
                    "sequence": step["sequence"],
                    "guide_start": step["guide_start"],
                    "guide_end": guide_end,
                    "target_start": step["target_start"],
                    "target_end": target_end,
                    "alignment_start": step["alignment_start"],
                    "alignment_end": step["alignment_start"] + 1,
                }
            )

    alignment_length = guide_length + dna_gaps
    for gap in gaps:
        gap["is_terminal"] = gap["alignment_start"] == 0 or gap["alignment_end"] == alignment_length

    return {
        "mismatch_count": len(mismatches),
        "rna_bulge_nt": rna_gaps,
        "dna_bulge_nt": dna_gaps,
        "edit_distance": len(mismatches) + rna_gaps + dna_gaps,
        "mismatch_details": [dict(mismatch) for mismatch in mismatches],
        "gaps": gaps,
    }


def _events_to_difference_record(events, guide_seq, target_seq):
    """Convert one alignment path into mismatch and gap output records."""
    mismatches = []
    gap_steps = []
    for kind, guide_position, target_position, column in events:
        if kind == "mismatch":
            guide_base = guide_seq[guide_position]
            target_base = target_seq[target_position]
            mismatches.append(
                {
                    "type": "substitution",
                    "guide_position": guide_position + 1,
                    "target_position": target_position + 1,
                    "guide_base": guide_base,
                    "target_base": target_base,
                    "substitution": f"{guide_base}>{target_base}",
                }
            )
        else:
            base = guide_seq[guide_position] if kind == "rna_bulge" else target_seq[target_position]
            gap_steps.append(
                {
                    "type": kind,
                    "sequence": base,
                    "guide_start": guide_position,
                    "target_start": target_position,
                    "alignment_start": column,
                }
            )
    return make_difference_record(mismatches, gap_steps, len(guide_seq))


def alignment_rank(alignment):
    """Return a stable display order; CFD selection belongs to scoring."""
    total_bulges = alignment["rna_bulge_nt"] + alignment["dna_bulge_nt"]
    terminal_gap_nt = sum(
        gap["length"] for gap in alignment["gaps"] if gap["is_terminal"]
    )
    mismatch_signature = tuple(
        (
            mismatch["guide_position"],
            mismatch["target_position"],
            mismatch["substitution"],
        )
        for mismatch in alignment["mismatch_details"]
    )
    gap_signature = tuple(
        (
            gap["alignment_start"],
            gap["type"],
            gap["sequence"],
        )
        for gap in alignment["gaps"]
    )
    return (
        alignment["edit_distance"],
        total_bulges,
        terminal_gap_nt,
        mismatch_signature,
        gap_signature,
    )


def align_with_gaps(
    guide_seq,
    target_seq,
    *,
    max_edit_distance=3,
    max_rna_bulge_nt=1,
    max_dna_bulge_nt=1,
    max_total_bulge_nt=1,
):
    """Yield every alignment within the edit and bulge limits.

    A match/substitution consumes both bases; an RNA/DNA bulge consumes
    only the corresponding strand. No CFD or best-hit choice is made here.
    """
    guide_length, target_length = len(guide_seq), len(target_seq)

    def walk(i, j, rna, dna, edits, events, guide_aligned, target_aligned):
        # Even the remaining length difference costs one edit per base.
        if edits + abs((guide_length - i) - (target_length - j)) > max_edit_distance:
            return
        if i == guide_length and j == target_length:
            alignment = _events_to_difference_record(events, guide_seq, target_seq)
            alignment.update(guide_alignment=guide_aligned, target_alignment=target_aligned)
            yield alignment
            return

        column = len(guide_aligned)
        if i < guide_length and j < target_length:
            mismatch = guide_seq[i] != target_seq[j]
            next_events = events + (("mismatch", i, j, column),) if mismatch else events
            yield from walk(i + 1, j + 1, rna, dna, edits + mismatch,
                            next_events, guide_aligned + guide_seq[i], target_aligned + target_seq[j])

        if rna + dna < max_total_bulge_nt:
            if i < guide_length and rna < max_rna_bulge_nt:
                yield from walk(i + 1, j, rna + 1, dna, edits + 1,
                                events + (("rna_bulge", i, j, column),),
                                guide_aligned + guide_seq[i], target_aligned + "-")
            if j < target_length and dna < max_dna_bulge_nt:
                yield from walk(i, j + 1, rna, dna + 1, edits + 1,
                                events + (("dna_bulge", i, j, column),),
                                guide_aligned + "-", target_aligned + target_seq[j])

    yield from walk(0, 0, 0, 0, 0, (), "", "")


def annotate_target_region(reference, start, end, pam_start, pam_end):
    """Annotate the DNA interval actually used by one alignment."""
    return [
        {
            "transcript_id": transcript["transcript_id"],
            "transcript_strand": transcript["strand"],
            "target": annotate_region(start, end, transcript),
            "pam": annotate_region(pam_start, pam_end, transcript),
        }
        for transcript in reference["prepared_transcripts"]
    ]


def find_candidate_matches(
    pam_20nt_index,
    candidates,
    *,
    max_edit_distance=3,
    max_rna_bulge_nt=1,
    max_dna_bulge_nt=1,
    max_total_bulge_nt=1,
    use_seed_filter=True,
    alignment_verifier=align_with_gaps,
):
    """Search every candidate against the string-keyed 20-nt PAM index."""
    extension = get_context_extension(
        max_edit_distance,
        max_rna_bulge_nt,
        max_dna_bulge_nt,
        max_total_bulge_nt,
    )
    if type(use_seed_filter) is not bool:
        raise ValueError("use_seed_filter must be True or False.")

    parameters = {
        "max_edit_distance": max_edit_distance,
        "max_rna_bulge_nt": max_rna_bulge_nt,
        "max_dna_bulge_nt": max_dna_bulge_nt,
        "max_total_bulge_nt": max_total_bulge_nt,
    }
    # candidates = list(candidates)
    rna_limit = min(max_rna_bulge_nt, max_total_bulge_nt, max_edit_distance)
    regions = get_short_segment_regions(max_edit_distance)
    short_segment_index = {}
    if use_seed_filter and regions and max_edit_distance > 0:
        short_segment_index = build_short_segment_index(
            pam_20nt_index, regions, rna_limit, extension
        )

    hits = []
    for candidate in candidates:
        guide = candidate["guide_seq"]
        if len(guide) != 20 or guide.strip("ACGT"):
            raise ValueError(
                "Each candidate must be a 20 nt sequence containing only " "uppercase A, C, G, and T."
            )

        if not use_seed_filter:
            locations = iter_site_locations(pam_20nt_index)
        elif max_edit_distance == 0:
            occurrences = pam_20nt_index.get(guide, ())
            locations = ((guide, number) for number in range(len(occurrences)))
        elif regions:
            locations = find_short_segment_candidates(guide, regions, short_segment_index)
        else:
            locations = iter_site_locations(pam_20nt_index)

        for sequence_key, number in locations:
            site = pam_20nt_index[sequence_key][number]
            reference = site["reference_info"]
            reference_id = reference["reference_id"]
            context = site["context_sequence"]
            alignments = []
            shortest = max(1, 20 - rna_limit)
            longest = min(len(context), 20 + extension)

            for length in range(shortest, longest + 1):
                target = context[-length:]
                if site["strand"] == "+":
                    start = site["pam_start"] - length
                    end = site["pam_start"]
                else:
                    start = site["pam_end"]
                    end = site["pam_end"] + length

                annotations = annotate_target_region(
                    reference,
                    start,
                    end,
                    site["pam_start"],
                    site["pam_end"],
                )
                for alignment in alignment_verifier(guide, target, **parameters):
                    alignment.update(
                        {
                            "target_seq": target,
                            "start": start,
                            "end": end,
                            "annotations": annotations,
                        }
                    )
                    alignments.append(alignment)

            if alignments:
                hits.append(
                    {
                        "guide_id": candidate["guide_id"],
                        "site_id": (
                            f"{reference_id}:{site['strand']}:" f"{site['pam_start']}:{site['pam_end']}"
                        ),
                        "reference_id": reference_id,
                        "species": site["species"],
                        "gene": site["gene"],
                        "strand": site["strand"],
                        "pam": site["pam"],
                        "pam_start": site["pam_start"],
                        "pam_end": site["pam_end"],
                        "context_complete": len(context) >= 20 + extension,
                        "alignments": sorted(alignments, key=alignment_rank),
                    }
                )

    return {
        "guides": candidates,
        "hits": hits,
        "search_parameters": {
            **parameters,
            "use_seed_filter": use_seed_filter,
            "pam_rule": "NGG",
            "both_strands": True,
            "site_scope": "indexed_complete_20nt_PAM_sites",
        },
    }
