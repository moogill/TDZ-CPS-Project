#!/usr/bin/env python3

""" This script was written with the aid of GPT-5.2 (OpenAI) """ 

import os
import pysam
import pandas as pd

#Load in the file containing E. coli Nissle 1917 simple sequence repeat (homopolymer tract) information
homopolymer_tracts_path = "/labs/asbhatt/mogill/Mathers/ALE_TDZ_vs_EcNissle/breseq_PE_N78/TDZ_Ancestor_homopolymer_tracts_with_features.csv"
homopolymer_tracts = pd.read_csv(homopolymer_tracts_path)

#Filter the SSR list to only include those >=6 bp in length.
homopolymer_tracts = homopolymer_tracts[homopolymer_tracts["length"] >= 6].copy()
print(f"Loaded {len(homopolymer_tracts)} homopolymer tracts (SSRs) ≥6 bp in length")

#Function to confirm whether a read overlaps a relevant SSR
def read_overlaps_inclusive_region(read_start0, read_end0_exclusive, region_start0, region_end0_inclusive):
    """
    read span:   [read_start0, read_end0_exclusive)  (0-based half-open)
    region span: [region_start0, region_end0_inclusive] (0-based inclusive)

    Overlap exists if:
      read_start <= region_end_inclusive AND read_end_exclusive > region_start
    """
    return (read_start0 <= region_end0_inclusive) and (read_end0_exclusive > region_start0)

#Function to classify SSR-overlapping reads as either reference, SSM-INDEL (1-2 bp) supporting, or supporting of a different, non-SSM-associated variant
def classify_read_in_ssr(
    read,
    ssr_start0,
    ssr_end0,
    *,
    allow_end_plus_one_insertions=True,
    allowed_insertion_base=None,
):
    """
    Classify a read relative to an SSR using STRICT logic.

    Categories (mutually exclusive; priority order):
      1) OUTSIDE_DEL:
           has a deletion that overlaps SSR but is not fully contained in SSR
           (i.e., deletes surrounding non-SSR bases too)
      2) GT2BP_INDEL:
           has a considered SSR INDEL >2 bp consistent with the SSR nucleotide
           - insertions must be SSR nucleotide
           - deletions must be fully contained in SSR
      3) NON_SSR_BASE_INSERTION:
           has an insertion (any length) anchored in SSR (or at end+1) whose inserted
           bases are NOT the SSR nucleotide (i.e., an SSR-local insertion but not SSM-consistent)
      4) SSM-INDEL:
           has considered SSR INDEL(s) 1-2 bp consistent with slipped-strand mispairing (SSM)
           - insertions are SSR nucleotide
           - deletions are fully contained in SSR
      5) REFERENCE:
           no SSR-local INDELs under the rules above

    Eligibility / denominator:
      Eligible reads = REFERENCE + SSM-INDEL only.
      OUTSIDE_DEL / GT2BP_INDEL / NON_SSR_BASE_INSERTION are excluded from eligible totals.

    Considered SSR events:
      Insertions:
        - anchor within [ssr_start0, ssr_end0] OR at ssr_end0+1 (if enabled)
        - base identity determines whether it's SSM-INDEL/GT2BP_INDEL vs NON_SSR_BASE_INSERTION
      Deletions:
        - ONLY if fully contained within [ssr_start0, ssr_end0]
        - deletions overlapping but not contained => OUTSIDE_DEL
    """
    out = {
        "category": "REFERENCE",

        # SSM-INDEL event counts (only SSM-consistent 1-2bp SSR indels)
        "single_bp_insertions": 0,
        "double_bp_insertions": 0,
        "single_bp_deletions": 0,
        "double_bp_deletions": 0,
        "ssm_indel_events_total": 0,

        # Informational counters for excluded categories
        "gt2bp_indel_ops_total": 0,          # >2bp SSM-consistent SSR indel ops
        "outside_del_ops_total": 0,          # del ops overlapping SSR but not contained
        "non_ssr_base_insertion_ops_total": 0,  # insertion ops in SSR/end+1 with non-SSR bases (any length)

        "event_descriptions": [],
    }

    if not read.cigar:
        return out

    ref_pos = read.reference_start
    query_pos = read.query_alignment_start

    saw_ssm = False
    saw_gt2bp = False
    saw_outside_del = False
    saw_non_ssr_base_insertion = False

    for cigar_op, cigar_len in read.cigar:
        # M/= /X
        if cigar_op in (0, 7, 8):
            ref_pos += cigar_len
            query_pos += cigar_len

        # I
        elif cigar_op == 1:
            ins_ref_pos = ref_pos

            in_ssr = ssr_start0 <= ins_ref_pos <= ssr_end0
            at_end_plus_one = allow_end_plus_one_insertions and (ins_ref_pos == ssr_end0 + 1)

            if in_ssr or at_end_plus_one:
                ins_seq = read.query_sequence[query_pos: query_pos + cigar_len]

                # If we can't retrieve sequence, ignore this insertion for SSR categorization
                if ins_seq is None or len(ins_seq) != cigar_len:
                    query_pos += cigar_len
                    continue

                ins_seq_u = ins_seq.upper()
                ssr_base_u = allowed_insertion_base.upper() if allowed_insertion_base else None

                is_ssr_base_insertion = (
                    (ssr_base_u is None) or (ins_seq_u == (ssr_base_u * cigar_len))
                )

                if is_ssr_base_insertion:
                    # SSM-consistent insertion
                    if cigar_len in (1, 2):
                        saw_ssm = True
                        if cigar_len == 1:
                            out["single_bp_insertions"] += 1
                            out["event_descriptions"].append(f"INS_1bp_{ins_seq_u}_at_{ins_ref_pos}")
                        else:
                            out["double_bp_insertions"] += 1
                            out["event_descriptions"].append(f"INS_2bp_{ins_seq_u}_at_{ins_ref_pos}")
                    elif cigar_len > 2:
                        saw_gt2bp = True
                        out["gt2bp_indel_ops_total"] += 1
                        out["event_descriptions"].append(f"INS_{cigar_len}bp_{ins_seq_u}_at_{ins_ref_pos}")
                else:
                    # Non-SSR-base insertion of ANY length in/at SSR => its own category
                    saw_non_ssr_base_insertion = True
                    out["non_ssr_base_insertion_ops_total"] += 1
                    out["event_descriptions"].append(
                        f"INS_{cigar_len}bp_NONSSR_{ins_seq_u}_at_{ins_ref_pos}"
                    )

            query_pos += cigar_len

        # D
        elif cigar_op == 2:
            del_start = ref_pos
            del_end = ref_pos + cigar_len - 1  # inclusive

            overlaps_ssr = (del_start <= ssr_end0) and (del_end >= ssr_start0)
            if overlaps_ssr:
                fully_contained = (del_start >= ssr_start0) and (del_end <= ssr_end0)

                if not fully_contained:
                    saw_outside_del = True
                    out["outside_del_ops_total"] += 1
                    out["event_descriptions"].append(f"DEL_{cigar_len}bp_OUTSIDE_{del_start}-{del_end}")
                else:
                    # Fully contained: treat as SSR deletion (SSM-consistent by construction)
                    if cigar_len in (1, 2):
                        saw_ssm = True
                        if cigar_len == 1:
                            out["single_bp_deletions"] += 1
                            out["event_descriptions"].append(f"DEL_1bp_at_{del_start}")
                        else:
                            out["double_bp_deletions"] += 1
                            out["event_descriptions"].append(f"DEL_2bp_at_{del_start}-{del_end}")
                    elif cigar_len > 2:
                        saw_gt2bp = True
                        out["gt2bp_indel_ops_total"] += 1
                        out["event_descriptions"].append(f"DEL_{cigar_len}bp_at_{del_start}-{del_end}")

            ref_pos += cigar_len

        # N
        elif cigar_op == 3:
            ref_pos += cigar_len

        # S
        elif cigar_op == 4:
            query_pos += cigar_len

        # H/P
        elif cigar_op in (5, 6):
            pass

    out["ssm_indel_events_total"] = (
        out["single_bp_insertions"]
        + out["double_bp_insertions"]
        + out["single_bp_deletions"]
        + out["double_bp_deletions"]
    )

    # Priority order (mutually exclusive)
    if saw_outside_del:
        out["category"] = "OUTSIDE_DEL"
    elif saw_gt2bp:
        out["category"] = "GT2BP_INDEL"
    elif saw_non_ssr_base_insertion:
        out["category"] = "NON_SSR_BASE_INSERTION"
    elif saw_ssm:
        out["category"] = "SSM-INDEL"
    else:
        out["category"] = "REFERENCE"

    return out

#Function for calculating SSM-INDEL frequencies in individual samples (i.e. .bam files) across relevant SSRs, using the above two functions
def process_bam_file(bam_file_path, output_directory, verbose=False, output_filename=None):
    if not os.path.exists(bam_file_path):
        raise FileNotFoundError(f"BAM file not found: {bam_file_path}")

    bam_index = bam_file_path + ".bai"
    if not os.path.exists(bam_index):
        raise FileNotFoundError(
            f"BAM index not found: {bam_index}. Please run 'samtools index {bam_file_path}'"
        )

    os.makedirs(output_directory, exist_ok=True)

    bam_file = pysam.AlignmentFile(bam_file_path, "rb")
    sample_name = os.path.basename(bam_file_path).replace(".bam", "")

    results = []

    print(f"\nProcessing BAM file: {bam_file_path}")
    print(f"Sample name: {sample_name}")

    for _, row in homopolymer_tracts.iterrows():
        ssr = row["tract"]
        length = int(row["length"])
        nucleotide = row["nucleotide"]
        seqid = row["seqid"]

        # 1-based inclusive -> 0-based inclusive
        start1 = int(row["start_inclusive"])
        end1 = int(row["end"])
        ssr_start0 = start1 - 1
        ssr_end0 = end1 - 1

        calc_len = ssr_end0 - ssr_start0 + 1
        if calc_len != length:
            print(f"WARNING: Length mismatch for SSR {ssr} at {seqid}:{start1}-{end1} (1-based)")
            print(f"  Calculated length: {calc_len}, Expected: {length}")

        fetch_start = max(0, ssr_start0 - 4)
        fetch_end = ssr_end0 + 1 + 4  # half-open

        if verbose:
            print(f"\n{'='*80}")
            print(f"SSR: {ssr} ({nucleotide} × {length})")
            print(f"SSR (1-based inclusive): {seqid}:{start1}-{end1}")
            print(f"SSR (0-based inclusive): {seqid}:{ssr_start0}-{ssr_end0}")
            print(f"Fetch (0-based half-open): {seqid}:{fetch_start}-{fetch_end}")

        # Read category counters
        reads_reference = 0
        reads_ssm_indel = 0
        reads_gt2bp = 0
        reads_outside_del = 0
        reads_non_ssr_base_insertion = 0

        # SSM-INDEL event counters (across SSM-INDEL reads)
        I1 = I2 = D1 = D2 = 0
        ssm_total_events = 0

        # Informational op counts
        gt2bp_indel_total_ops = 0
        outside_del_total_ops = 0
        non_ssr_base_insertion_total_ops = 0

        try:
            reads_iterator = bam_file.fetch(seqid, fetch_start, fetch_end)
        except Exception as e:
            print(f"Error fetching reads for {seqid}:{start1}-{end1}: {e}")
            results.append([
                sample_name, seqid, ssr, start1, end1, length, nucleotide,

                0, 0, 0, 0, 0, 0,  # reference, ssm-indel, gt2bp, outside_del, non_ssr_base_insertion, eligible

                0, 0, 0, 0,        # I1 I2 D1 D2
                0,                 # SSM total events

                0,                 # gt2bp ops
                0,                 # outside-del ops
                0,                 # non-SSR-base insertion ops

                0.0,               # SSM-INDEL read frequency among eligible
            ])
            continue

        for read in reads_iterator:
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if not read.cigar or read.reference_end is None:
                continue

            if not read_overlaps_inclusive_region(read.reference_start, read.reference_end, ssr_start0, ssr_end0):
                continue

            cls = classify_read_in_ssr(
                read,
                ssr_start0,
                ssr_end0,
                allow_end_plus_one_insertions=True,
                allowed_insertion_base=nucleotide,
            )

            cat = cls["category"]

            if cat == "OUTSIDE_DEL":
                reads_outside_del += 1
                outside_del_total_ops += cls["outside_del_ops_total"]
                if verbose and cls["event_descriptions"]:
                    print(f"  [OUTSIDE_DEL] Read {read.query_name}: {', '.join(cls['event_descriptions'])}")

            elif cat == "GT2BP_INDEL":
                reads_gt2bp += 1
                gt2bp_indel_total_ops += cls["gt2bp_indel_ops_total"]
                if verbose and cls["event_descriptions"]:
                    print(f"  [GT2BP_INDEL] Read {read.query_name}: {', '.join(cls['event_descriptions'])}")

            elif cat == "NON_SSR_BASE_INSERTION":
                reads_non_ssr_base_insertion += 1
                non_ssr_base_insertion_total_ops += cls["non_ssr_base_insertion_ops_total"]
                if verbose and cls["event_descriptions"]:
                    print(f"  [NON_SSR_BASE_INSERTION] Read {read.query_name}: {', '.join(cls['event_descriptions'])}")

            elif cat == "SSM-INDEL":
                reads_ssm_indel += 1
                I1 += cls["single_bp_insertions"]
                I2 += cls["double_bp_insertions"]
                D1 += cls["single_bp_deletions"]
                D2 += cls["double_bp_deletions"]
                ssm_total_events += cls["ssm_indel_events_total"]
                if verbose and cls["event_descriptions"]:
                    print(f"  [SSM-INDEL] Read {read.query_name}: {', '.join(cls['event_descriptions'])}")

            else:
                reads_reference += 1

        # Eligible reads exclude GT2BP_INDEL, OUTSIDE_DEL, and NON_SSR_BASE_INSERTION
        reads_eligible = reads_reference + reads_ssm_indel
        ssm_read_freq = reads_ssm_indel / reads_eligible if reads_eligible else 0.0

        results.append([
            sample_name, seqid, ssr, start1, end1, length, nucleotide,

            reads_reference,
            reads_ssm_indel,
            reads_gt2bp,
            reads_outside_del,
            reads_non_ssr_base_insertion,
            reads_eligible,

            I1, I2, D1, D2,
            ssm_total_events,

            gt2bp_indel_total_ops,
            outside_del_total_ops,
            non_ssr_base_insertion_total_ops,

            ssm_read_freq,
        ])

    bam_file.close()

    default_name = f"{sample_name}_STRICT_ssr_indel_read_categories.tsv"
    out_name = output_filename if output_filename else default_name
    output_path = os.path.join(output_directory, out_name)

    header = [
        "Sample_Name", "SeqID", "SSR",
        "Start_Inclusive_1based", "End_Inclusive_1based",
        "Length", "Nucleotide",

        "STRICT_Reads_REFERENCE_no_ssr_indel",
        "STRICT_Reads_SSM-INDEL_has_1to2bp_ssr_indel",
        "STRICT_Reads_GT2BP_INDEL_has_gt2bp_ssr_indel",
        "STRICT_Reads_OUTSIDE_DEL_overlaps_ssr_but_not_contained",
        "STRICT_Reads_NON_SSR_BASE_INSERTION_in_ssr_or_endplus1",
        "STRICT_Reads_ELIGIBLE_REFERENCEplusSSM-INDEL",

        "STRICT_SSM-INDEL_Single_BP_Insertions",
        "STRICT_SSM-INDEL_Double_BP_Insertions",
        "STRICT_SSM-INDEL_Single_BP_Deletions",
        "STRICT_SSM-INDEL_Double_BP_Deletions",
        "STRICT_SSM-INDEL_Total_1to2bp_INDEL_Events",

        "STRICT_GT2BP_INDEL_Total_gt2bp_INDEL_Ops",
        "STRICT_OUTSIDE_DEL_Total_overlapping_not_contained_DEL_Ops",
        "STRICT_NON_SSR_BASE_INSERTION_Total_ops",

        "STRICT_SSM-INDEL_Read_Frequency_among_ELIGIBLE",
    ]

    with open(output_path, "w", newline="") as tsv_file:
        tsv_file.write("\t".join(header) + "\n")
        for r in results:
            tsv_file.write("\t".join(map(str, r)) + "\n")

    # Row layout:
    # 0 sample,1 seqid,2 ssr,3 start1,4 end1,5 len,6 nuc,
    # 7 reference,8 ssm,9 gt2bp,10 outside_del,11 non_ssr_ins,12 eligible, ...
    print(f"\n{'='*80}")
    print(f"✓ Results written to: {output_path}")
    print(f"✓ Processed {len(results)} SSRs (≥6bp)")
    print(f"✓ SSRs with any eligible reads: {sum(1 for r in results if r[12] > 0)}")
    print(f"✓ SSRs with any SSM-INDEL reads: {sum(1 for r in results if r[8] > 0)}")
    print(f"✓ SSRs with any GT2BP_INDEL reads: {sum(1 for r in results if r[9] > 0)}")
    print(f"✓ SSRs with any OUTSIDE_DEL reads: {sum(1 for r in results if r[10] > 0)}")
    print(f"✓ SSRs with any NON_SSR_BASE_INSERTION reads: {sum(1 for r in results if r[11] > 0)}")
    print(f"{'='*80}\n")

#Python script initialization per sample (i.e. per .bam file input)
if __name__ == "__main__":
    import sys

    if len(sys.argv) < 3:
        print("Usage: python script.py <bam_file_path> <output_directory> [output_filename.tsv] [--verbose]")
        sys.exit(1)

    bam_file_path = sys.argv[1]
    output_directory = sys.argv[2]

    output_filename = None
    verbose = False

    for arg in sys.argv[3:]:
        if arg == "--verbose":
            verbose = True
        else:
            output_filename = arg

    process_bam_file(
        bam_file_path,
        output_directory,
        verbose=verbose,
        output_filename=output_filename,
    )