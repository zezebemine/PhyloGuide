def overlap_length(start, end, region_start, region_end):
    return max(0, min(end, region_end) - max(start, region_start))


def prepare_transcript_annotations(transcripts, sequence_length):
    """Prepare exon, intron, CDS and UTR regions for repeated annotation.

    input example:
        transcripts = [
            {
                "transcript_id": "tx1",
                "strand": "+",
                "exons": [(10, 100), (200, 300)],
                "cds": [(30, 100), (200, 270)],
            }
        ]
    """
    prepared = []

    for transcript in transcripts or []:
        transcript_id = transcript["transcript_id"]
        strand = transcript["strand"]

        # check input
        exons = sorted(tuple(interval) for interval in transcript["exons"])
        cds = transcript.get("cds")
        if cds is not None:
            cds = sorted(tuple(interval) for interval in cds)
        if not exons:
            raise ValueError("Each transcript must contain at least one exon interval.")

        for intervals in (exons, cds or []):
            for start, end in intervals:
                if not isinstance(start, int) or not isinstance(end, int):
                    raise ValueError("Annotation coordinates must be integers.")
                if not 0 <= start < end <= sequence_length:
                    raise ValueError(
                        "Annotation intervals must lie within the input DNA, " "with start less than end."
                    )
            for previous, current in zip(intervals, intervals[1:]):
                if previous[1] > current[0]:
                    raise ValueError(
                        "Exon intervals and CDS intervals must not overlap " "within a transcript."
                    )

        for start, end in cds or []:
            covered = sum(overlap_length(start, end, exon_start, exon_end) for exon_start, exon_end in exons)
            if covered != end - start:
                raise ValueError("Each CDS interval must lie within an exon of its transcript.")

        ordered_exons = exons if strand == "+" else exons[::-1]
        numbered_exons = []
        coding_number = 0
        for exon_number, (start, end) in enumerate(ordered_exons, 1):
            coding_exon_number = None
            if cds and any(overlap_length(start, end, cds_start, cds_end) for cds_start, cds_end in cds):
                coding_number += 1
                coding_exon_number = coding_number
            numbered_exons.append(
                {
                    "start": start,
                    "end": end,
                    "exon_number": exon_number,
                    "coding_exon_number": coding_exon_number,
                }
            )

        introns = []
        for number, (left, right) in enumerate(zip(numbered_exons, numbered_exons[1:]), 1):
            start = min(left["end"], right["end"])
            end = max(left["start"], right["start"])
            if start < end:
                introns.append({"start": start, "end": end, "intron_number": number})

        regions = {
            "cds": cds or [],
            "utr5": [],
            "utr3": [],
            "noncoding_exon": [],
        }
        if cds:
            coding_start = cds[0][0]
            coding_end = cds[-1][1]
            left_utr = "utr5" if strand == "+" else "utr3"
            right_utr = "utr3" if strand == "+" else "utr5"
            for start, end in exons:
                left_end = min(end, coding_start)
                if start < left_end:
                    regions[left_utr].append((start, left_end))
                right_start = max(start, coding_end)
                if right_start < end:
                    regions[right_utr].append((right_start, end))
        elif cds == []:
            regions["noncoding_exon"] = exons

        prepared.append(
            {
                "transcript_id": transcript_id,
                "strand": strand,
                "exons": numbered_exons,
                "introns": introns,
                "regions": regions,
                "coding_annotation_known": cds is not None,
            }
        )

    return prepared


def annotate_region(start, end, transcript):
    """Annotate one interval against one prepared transcript.

    transcript returned by prepare_transcript_annotations
    """
    exons = []
    for exon in transcript["exons"]:
        overlap = overlap_length(start, end, exon["start"], exon["end"])
        if overlap:
            exons.append(
                {
                    "exon_number": exon["exon_number"],
                    "coding_exon_number": exon["coding_exon_number"],
                    "overlap_nt": overlap,
                }
            )

    introns = []
    for intron in transcript["introns"]:
        overlap = overlap_length(start, end, intron["start"], intron["end"])
        if overlap:
            introns.append(
                {
                    "intron_number": intron["intron_number"],
                    "overlap_nt": overlap,
                }
            )

    counts = {}
    for name, intervals in transcript["regions"].items():
        counts[f"{name}_nt"] = sum(
            overlap_length(start, end, region_start, region_end) for region_start, region_end in intervals
        )

    exon_nt = sum(exon["overlap_nt"] for exon in exons)
    intron_nt = sum(intron["overlap_nt"] for intron in introns)
    unknown_nt = exon_nt - sum(counts.values())
    outside_nt = end - start - exon_nt - intron_nt

    crosses_cds_utr = None
    if transcript["coding_annotation_known"] or exon_nt == 0:
        crosses_cds_utr = counts["cds_nt"] > 0 and counts["utr5_nt"] + counts["utr3_nt"] > 0
    else:
        for name in counts:
            counts[name] = None

    return {
        "exons": exons,
        "introns": introns,
        "cds_nt": counts["cds_nt"],
        "utr5_nt": counts["utr5_nt"],
        "utr3_nt": counts["utr3_nt"],
        "noncoding_exon_nt": counts["noncoding_exon_nt"],
        "intron_nt": intron_nt,
        "unknown_nt": unknown_nt,
        "outside_transcript_nt": outside_nt,
        "crosses_exon_intron": bool(exons and introns),
        "crosses_cds_utr": crosses_cds_utr,
    }


def get_context_extension(
    max_edit_distance,
    max_rna_bulge_nt,
    max_dna_bulge_nt,
    max_total_bulge_nt,
):
    """Validate search limits and return the required extra DNA context."""
    parameters = {
        "max_edit_distance": max_edit_distance,
        "max_rna_bulge_nt": max_rna_bulge_nt,
        "max_dna_bulge_nt": max_dna_bulge_nt,
        "max_total_bulge_nt": max_total_bulge_nt,
    }
    for name, value in parameters.items():
        if type(value) is not int or value < 0:
            raise ValueError(f"{name} must be a non-negative integer.")

    return min(max_dna_bulge_nt, max_total_bulge_nt, max_edit_distance)


def find_pam_sites(
    sequence,
    prepared_transcripts=None,
    *,
    max_edit_distance=3,
    max_rna_bulge_nt=1,
    max_dna_bulge_nt=1,
    max_total_bulge_nt=1,
):
    """
    Yield all complete 20 nt + NGG sites on both DNA strands.

    example output:
        {
            "sequence": "ACGT...",
            "pam": "AGG",
            "strand": "+",
            "start": 10,
            "end": 30,
            "pam_start": 30,
            "pam_end": 33,
            "context_sequence": "...",
            "context_start": 9,
            "context_end": 30,
            "context_complete": True,
            "annotations": [...],
        }
    """
    if any(base not in "ACGT" for base in sequence):
        raise ValueError("The input sequence may contain only uppercase A, C, G, and T.")

    extension = get_context_extension(
        max_edit_distance,
        max_rna_bulge_nt,
        max_dna_bulge_nt,
        max_total_bulge_nt,
    )
    transcripts = prepared_transcripts or []
    complement_table = str.maketrans("ACGT", "TGCA")

    gg_position = sequence.find("GG", 21)
    while gg_position != -1:
        pam_start = gg_position - 1
        pam_end = pam_start + 3
        start = pam_start - 20
        end = pam_start
        context_start = max(0, start - extension)
        context_end = end
        context_sequence = sequence[context_start:context_end]

        annotations = [
            {
                "transcript_id": transcript["transcript_id"],
                "transcript_strand": transcript["strand"],
                "protospacer": annotate_region(start, end, transcript),
                "pam": annotate_region(pam_start, pam_end, transcript),
                "context": annotate_region(context_start, context_end, transcript),
            }
            for transcript in transcripts
        ]
        yield {
            "sequence": sequence[start:end],
            "pam": sequence[pam_start:pam_end],
            "strand": "+",
            "start": start,
            "end": end,
            "pam_start": pam_start,
            "pam_end": pam_end,
            "context_sequence": context_sequence,
            "context_start": context_start,
            "context_end": context_end,
            "context_complete": len(context_sequence) == 20 + extension,
            "annotations": annotations,
        }
        gg_position = sequence.find("GG", gg_position + 1)

    cc_position = sequence.find("CC")
    while 0 <= cc_position <= len(sequence) - 23:
        pam_start = cc_position
        pam_end = cc_position + 3
        start = pam_end
        end = start + 20
        context_start = start
        context_end = min(len(sequence), end + extension)

        guide_sequence = sequence[start:end].translate(complement_table)[::-1]
        pam_sequence = sequence[pam_start:pam_end].translate(complement_table)[::-1]
        context_sequence = sequence[context_start:context_end].translate(complement_table)[::-1]
        annotations = [
            {
                "transcript_id": transcript["transcript_id"],
                "transcript_strand": transcript["strand"],
                "protospacer": annotate_region(start, end, transcript),
                "pam": annotate_region(pam_start, pam_end, transcript),
                "context": annotate_region(context_start, context_end, transcript),
            }
            for transcript in transcripts
        ]
        yield {
            "sequence": guide_sequence,
            "pam": pam_sequence,
            "strand": "-",
            "start": start,
            "end": end,
            "pam_start": pam_start,
            "pam_end": pam_end,
            "context_sequence": context_sequence,
            "context_start": context_start,
            "context_end": context_end,
            "context_complete": len(context_sequence) == 20 + extension,
            "annotations": annotations,
        }
        cc_position = sequence.find("CC", cc_position + 1)


def prepare_references(genes):
    """Copy reference records and prepare their transcript annotations once."""
    references = {}
    for number, gene in enumerate(genes, 1):
        reference_id = gene.get("reference_id", f"ref_{number}")
        if not isinstance(reference_id, str) or not reference_id.strip():
            raise ValueError("reference_id should be a non-empty string.")
        if reference_id in references:
            raise ValueError("reference_id should be unique.")

        reference = dict(gene)
        reference["reference_id"] = reference_id
        reference["prepared_transcripts"] = prepare_transcript_annotations(
            gene.get("transcripts"), len(gene["sequence"])
        )
        references[reference_id] = reference
    return references


def _prepare_target_scope(wanted_species, target_genes_by_species):
    wanted = set(wanted_species)
    if not wanted:
        raise ValueError("At least one wanted_species is required.")

    target_genes = {}
    for species in wanted:
        genes = target_genes_by_species.get(species)
        if not isinstance(genes, (list, tuple, set)) or not genes:
            raise ValueError(f"Target genes list is required for wanted_species {species}.")
        target_genes[species] = set(genes)
    return wanted, target_genes


def build_index_and_candidates(
    genes,
    wanted_species,
    target_genes_by_species,
    max_edit_distance=3,
    max_rna_bulge_nt=1,
    max_dna_bulge_nt=1,
    max_total_bulge_nt=1,
):
    """
    Build the complete PAM index and unique target-guide candidates together.

    example input:
        genes = [
            {
                "reference_id": "human_TP53",
                "species": "human",
                "gene": "TP53",
                "sequence": (
                    "ACGTACGTACGTACGTACGTAGG"
                    "TTAACCGGTTAACCGGTTAACCGG"
                    "GCTAGCTAGCTAGCTAGCTATGG"
                ),
                "transcripts": [
                    {
                        "transcript_id": "human_TP53_tx1",
                        "strand": "+",
                        "exons": [
                            (0, 30),
                            (40, 70),
                        ],
                        "cds": [
                            (5, 30),
                            (40, 65),
                        ],
                    }
                ],
            },
        ]
    """
    get_context_extension(
        max_edit_distance,
        max_rna_bulge_nt,
        max_dna_bulge_nt,
        max_total_bulge_nt,
    )
    wanted, target_genes = _prepare_target_scope(wanted_species, target_genes_by_species)

    index = {}
    candidate_sequences = set()
    references = prepare_references(genes)

    for reference in references.values():
        species = reference["species"]
        gene = reference["gene"]
        reference_info = {
            "reference_id": reference["reference_id"],
            "species": species,
            "gene": gene,
            "sequence_length": len(reference["sequence"]),
            "prepared_transcripts": reference["prepared_transcripts"],
        }

        sites = find_pam_sites(
            reference["sequence"],
            reference["prepared_transcripts"],
            max_edit_distance=max_edit_distance,
            max_rna_bulge_nt=max_rna_bulge_nt,
            max_dna_bulge_nt=max_dna_bulge_nt,
            max_total_bulge_nt=max_total_bulge_nt,
        )
        for site in sites:
            sequence_key = site["sequence"]
            site["species"] = species
            site["gene"] = gene
            site["reference_id"] = reference["reference_id"]
            site["reference_info"] = reference_info
            index.setdefault(sequence_key, []).append(site)

            if species in wanted and gene in target_genes[species]:
                candidate_sequences.add(sequence_key)

    candidates = [
        {
            "guide_id": f"g{number}",
            "guide_seq": seq,
        }
        for number, seq in enumerate(sorted(candidate_sequences), 1)
    ]
    return index, candidates
