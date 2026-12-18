#!/usr/bin/env python3
"""
Filter trimmed experimental paired-end reads against negative controls
=======================================================================

This TOPP2_BSA program is the filtering stage that follows pair-synchronous
trimming by PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py. It expects the paired
trimmed R1 and R2 FASTQ files in the two TOPP2_BSA STEPTWO A directories
named below. The paired trimming program must be run first so that R1 and R2
records are kept together and share matching mate identifiers.

Do not run the standalone R1 and R2 trimming scripts separately before this
filter. Those standalone results are not guaranteed to remain pair-synchronous.
Run run_paired_read_trimming_TOPP2_BSA.slurm instead; it calls the paired
trimming driver, which in turn calls both R1 and R2 trimming functions.

After paired trimming succeeds, this program loads the three BSA
negative-control sample pairs, combines their sequences into one comparison
set, and processes each of the 6 listed experimental sample pairs.

For each experimental pair:
1. Read R1 and R2 FASTQ records in lockstep. Check that the files end together
   and that the read identifiers identify the same pair; retain the sequences
   and R1 ``junction_probe`` metadata. Quality scores and original identifiers
   are discarded.
2. Remove duplicate sequence pairs from the comparison work, while preserving
   the order and multiplicity of retained experimental records. Compare each
   distinct experimental pair with length-compatible negative-control pairs.
   The R1 and R2 edit distances must both be within their respective 20%
   length-based limits against the same negative-control pair for a match.
3. Group distinct experimental pairs by R1, then use RapidFuzz's batched
   distance matrix to compare each unique experimental R1 once. Process small
   query/control blocks so pairs already identified as BSA-like can stop early
   without allocating a matrix for the entire dataset.
4. Drop pairs that match a negative control; retain pairs for which no single
   negative-control pair matches both reads.
5. Write the retained R1 and R2 sequences as compressed FASTA files, with
   generated identifiers. The R1 header preserves ``junction_probe`` so Stage
   A can determine adaptor status against the transcript reference.

Run this program with `--resume` to reuse a sample's existing outputs when both
compressed FASTA files parse through EOF with matching consecutive generated
IDs and an R1 junction-probe field. This check does not verify input provenance,
parameter settings, or the expected record count: even two valid files
truncated at the same record, or two empty FASTAs, can pass. Regenerate outputs
without `--resume` when inputs or settings change, or completion is uncertain.
The writer writes directly to the final paths rather than publishing an atomic
pair of files.

Important behavior and limitations:
- `load_trimmed_pairs` discards input quality scores but preserves the short
  raw junction probe. Output is FASTA, which stores sequences and the probe
  without inventing quality scores.
- The code stores the negative pairs, experimental pairs, chunks, and retained
  pairs in memory. Deduplication and length grouping reduce redundant work, but
  the approximate R1 search still compares each distinct experimental R1 with
  many length-compatible control R1 sequences. Large datasets may take a long
  time even though the distance calculation itself is implemented in RapidFuzz.
- The `UNIQUE_filtered` output name does not mean retained records are unique:
  deduplication reduces comparison work only. Original read IDs and qualities
  are not recoverable from the output.
- This script compares already-trimmed sequences to BSA controls; it does not
  independently validate viral or adaptor boundaries. Those decisions are made
  by the paired trimmer, and ambiguous junctions require downstream assessment.
- Paths, sample lists, and thread settings are hard-coded for the original
  environment and must be adjusted before use elsewhere.

The script imports Biopython, NumPy, and RapidFuzz in addition to Python
standard library modules. NumPy holds RapidFuzz's batched distance results.
`threshold` is a maximum edit-distance fraction, not a read quality threshold.
All configured input files must be present and readable. When inputs are
loaded, unequal mate counts or mismatched identifiers stop the run; `--resume`
does not parse experimental inputs for samples whose outputs are skipped.

Author: Pontius
Date: 11_17_2026
"""

# Standard-library modules:
# - os builds paths and creates the output directory.
# - gzip reads compressed FASTQ input and writes compressed FASTA output.
import os
import gzip
import argparse
from itertools import zip_longest
# Biopython parses FASTQ input and writes FASTA sequence records.
from Bio import SeqIO
# `Seq` wraps a string as a Biopython sequence object for output records.
from Bio.Seq import Seq
# NumPy indexes the compact result matrices produced by RapidFuzz.
import numpy as np
from rapidfuzz import process
# RapidFuzz supplies a fast Levenshtein edit-distance implementation.
from rapidfuzz.distance import Levenshtein

# === USER CONFIGURATION ===
# Input directories hold the pair-synchronized trimmed R1 and R2 files produced
# by PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py. Do not point these paths at
# independently generated standalone trimming outputs.
input_dir_r1 = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
input_dir_r2 = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
# The negative controls are read from the same locations as the experimental
# reads, but these names make their role explicit below.
neg_control_dir_r1 = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
neg_control_dir_r2 = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
# Write results directly to the existing STEPTWO B output directory.
# Create it if absent; reuse it if it already exists.
output_dir = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/"
os.makedirs(output_dir, exist_ok=True)

# Maximum allowed edit distance for each read, as a fraction of that
# experimental read's length. The `int` conversion below rounds the limit down.
threshold = 0.20
MAX_JUNCTION_PROBE_LENGTH = 32
# Number of distinct-R1 groups handled before progress is reported.
chunk_size = 10000
# RapidFuzz releases the GIL while computing distance matrices, so use its
# native threads rather than creating many Python processes that each copy or
# serialize the large negative-control data set.
num_workers = 32
query_batch_size = 128
control_batch_size = 100000

# === MAIN FUNCTIONS ===

def normalized_read_id(record, expected_mate, input_path, record_number):
    """
    Return a FASTQ record's identifier without its conventional mate marker.

    Most paired FASTQs use the same identifier for both mates. Some append
    `/1` and `/2`; Illumina CASAVA headers instead put the mate number in the
    second whitespace-delimited field. Accept either convention, but reject a
    marker that says the record came from the wrong mate file.
    """
    fields = record.description.split()
    read_id = fields[0]

    if read_id.endswith("/1") or read_id.endswith("/2"):
        mate_number = read_id[-1]
        if mate_number != expected_mate:
            raise ValueError(
                "Unexpected /{} mate marker at record {} in {}; expected /{}."
                .format(mate_number, record_number, input_path, expected_mate)
            )
        read_id = read_id[:-2]

    if len(fields) > 1:
        casava_mate = fields[1].split(":", 1)[0]
        if casava_mate in ("1", "2") and casava_mate != expected_mate:
            raise ValueError(
                "Unexpected CASAVA mate marker {} at record {} in {}; "
                "expected {}.".format(
                    casava_mate, record_number, input_path, expected_mate
                )
            )

    return read_id


def load_trimmed_pairs(r1_file, r2_file):
    """
    Load sequence pairs from two compressed FASTQ files.
    
    Args:
        r1_file (str): Path to the R1 trimmed FASTQ file.
        r2_file (str): Path to the R2 trimmed FASTQ file.
    
    Returns:
        list: Pairs [(trimmed_R1, trimmed_R2, junction_probe), ...].

    Sequences and the R1 junction probe are kept; identifiers and per-base
    qualities are discarded.
    Before each pair is accepted, the loader checks that the mate identifiers
    agree and that neither FASTQ ends before the other.
    """
    pairs = []
    # gzip.open decompresses each file as SeqIO parses its FASTQ records.
    with gzip.open(r1_file, "rt") as r1_handle, gzip.open(r2_file, "rt") as r2_handle:
        r1_records = SeqIO.parse(r1_handle, "fastq")
        r2_records = SeqIO.parse(r2_handle, "fastq")
        for record_number, (r1_record, r2_record) in enumerate(
            zip_longest(r1_records, r2_records), 1
        ):
            if r1_record is None or r2_record is None:
                ended_path = r1_file if r1_record is None else r2_file
                raise ValueError(
                    "Paired FASTQ files have different record counts: {} "
                    "ended before pair {}.".format(ended_path, record_number)
                )

            r1_id = normalized_read_id(r1_record, "1", r1_file, record_number)
            r2_id = normalized_read_id(r2_record, "2", r2_file, record_number)
            if r1_id != r2_id:
                raise ValueError(
                    "R1/R2 identifiers do not match at pair {}: {!r} in {} "
                    "versus {!r} in {}.".format(
                        record_number, r1_id, r1_file, r2_id, r2_file
                    )
                )

            # The junction probe is needed later to restore the original
            # viral/adaptor boundary after sequence-based filtering.
            metadata = dict(
                field.split("=", 1)
                for field in r1_record.description.split()[1:]
                if "=" in field
            )
            junction_probe = metadata.get("junction_probe")
            if junction_probe is None:
                raise ValueError(
                    "Missing junction_probe metadata for pair {} in {}. "
                    "Rerun paired trimming before BSA filtering.".format(
                        r1_id, r1_file
                    )
                )
            if junction_probe != "none" and (
                len(junction_probe) > MAX_JUNCTION_PROBE_LENGTH
                or any(base not in "ACGTN" for base in junction_probe.upper())
            ):
                raise ValueError(
                    "Invalid junction_probe metadata for pair {} in {}.".format(
                        r1_id, r1_file
                    )
                )
            pairs.append(
                (str(r1_record.seq), str(r2_record.seq), junction_probe.upper())
            )
    return pairs


def group_negative_pairs(neg_pairs):
    """
    Group negative-control pairs by R1 sequence and its length.

    Each distinct negative R1 is checked only once for an experimental R1.
    Its associated R2 sequences are retained so the paired-read match rule is
    still evaluated against the same original negative-control pair.
    """
    pairs_by_r1 = {}
    for neg_r1, neg_r2 in neg_pairs:
        pairs_by_r1.setdefault(neg_r1, []).append(neg_r2)

    groups = {}
    for neg_r1, neg_r2_sequences in pairs_by_r1.items():
        groups.setdefault(len(neg_r1), []).append(neg_r1)
    return pairs_by_r1, groups


def filter_chunk_chunk(
    chunk,
    neg_pairs,
    max_diff_frac=threshold,
    control_r1_by_cutoff=None
):
    """
    Retain experimental pairs that do not match any negative-control pair.
    
    Args:
        chunk (list): A chunk of (R1, [R2, ...]) groups for distinct experimental reads.
        neg_pairs (tuple): (R1-to-R2 mapping, R1 sequences grouped by length).
        max_diff_frac (float): Maximum allowed edit distance as a fraction of
            each experimental read's length.
        control_r1_by_cutoff (dict, optional): Reusable lists of length-eligible
            control R1 sequences, keyed by their experimental edit-distance cutoff.
    
    Returns:
        list: List of experimental pairs that passed filtering.
    """
    neg_r2_by_r1, neg_r1_by_length = neg_pairs
    queries_by_cutoff = {}
    for exp_r1, exp_r2_sequences in chunk:
        # R1 strings with the same length-based cutoff can share one distance
        # matrix. Each query is still checked against its own length-compatible
        # control sequences; a few extra controls in the shared matrix cannot
        # pass the edit-distance check if their length difference is too large.
        max_diff_r1 = int(len(exp_r1) * max_diff_frac)
        queries_by_cutoff.setdefault(max_diff_r1, []).append(
            (exp_r1, exp_r2_sequences)
        )

    passing = []
    for max_diff_r1, query_groups in queries_by_cutoff.items():
        if control_r1_by_cutoff is not None:
            control_r1_sequences = control_r1_by_cutoff[max_diff_r1]
        else:
            min_query_length = min(len(exp_r1) for exp_r1, _ in query_groups)
            max_query_length = max(len(exp_r1) for exp_r1, _ in query_groups)
            min_control_length = min_query_length - max_diff_r1
            max_control_length = max_query_length + max_diff_r1

            # A Levenshtein distance cannot be smaller than the difference in
            # sequence lengths. Exclude controls outside the union of possible
            # lengths before computing any matrix cells.
            control_r1_sequences = [
                neg_r1
                for neg_r1_length, r1_sequences in neg_r1_by_length.items()
                if min_control_length <= neg_r1_length <= max_control_length
                for neg_r1 in r1_sequences
            ]

        for query_start in range(0, len(query_groups), query_batch_size):
            query_batch = query_groups[
                query_start:query_start + query_batch_size
            ]
            # Keep each query's R2 mates separate: a single negative-control
            # pair must match both ends before that experimental pair is removed.
            unmatched_r2_by_query = [
                set(exp_r2_sequences)
                for _, exp_r2_sequences in query_batch
            ]

            # Compare blocks instead of constructing a huge query-by-control
            # matrix. If all R2s for an R1 have found matching BSA mates, that
            # query is omitted from subsequent control blocks.
            for control_start in range(
                0, len(control_r1_sequences), control_batch_size
            ):
                active_query_indexes = [
                    index for index, unmatched in enumerate(unmatched_r2_by_query)
                    if unmatched
                ]
                if not active_query_indexes:
                    break

                control_batch = control_r1_sequences[
                    control_start:control_start + control_batch_size
                ]
                r1_distances = process.cdist(
                    [
                        query_batch[index][0]
                        for index in active_query_indexes
                    ],
                    control_batch,
                    scorer=Levenshtein.distance,
                    score_cutoff=max_diff_r1,
                    workers=num_workers,
                    dtype=np.int32
                )

                # The matrix row gives the R1 distance to each control in this
                # block. Only passing R1 candidates need their paired R2s checked.
                for row_index, query_index in enumerate(active_query_indexes):
                    exp_r1 = query_batch[query_index][0]
                    unmatched_exp_r2 = unmatched_r2_by_query[query_index]
                    for control_index in np.flatnonzero(
                        r1_distances[row_index] <= max_diff_r1
                    ):
                        neg_r1 = control_batch[int(control_index)]
                        for exp_r2 in tuple(unmatched_exp_r2):
                            max_diff_r2 = int(len(exp_r2) * max_diff_frac)
                            for neg_r2 in neg_r2_by_r1[neg_r1]:
                                if abs(len(exp_r2) - len(neg_r2)) > max_diff_r2:
                                    continue
                                if Levenshtein.distance(
                                    exp_r2,
                                    neg_r2,
                                    score_cutoff=max_diff_r2
                                ) <= max_diff_r2:
                                    unmatched_exp_r2.remove(exp_r2)
                                    break
                        if not unmatched_exp_r2:
                            break

            # Any R2 still unmatched has no BSA pair close in both reads.
            for query_index, unmatched_exp_r2 in enumerate(
                unmatched_r2_by_query
            ):
                exp_r1 = query_batch[query_index][0]
                passing.extend(
                    (exp_r1, exp_r2) for exp_r2 in unmatched_exp_r2
                )
    return passing


def process_experiment_and_filter(r1_file, r2_file, neg_pairs):
    """
    Load one experimental sample, split it into chunks, and filter those chunks.
    
    Args:
        r1_file (str): Path to the experimental R1 trimmed FASTQ file.
        r2_file (str): Path to the experimental R2 trimmed FASTQ file.
        neg_pairs (tuple): Negative-control R2 sequences indexed by R1, plus
            R1 groups indexed by sequence length.
    
    Returns:
        list: Filtered experimental pairs [(R1, R2, junction_probe), ...].
    """
    # Load all experimental pairs and make a distinct work list. Repeated pairs
    # have identical filtering results, so only one copy needs comparison.
    exp_pairs = load_trimmed_pairs(r1_file, r2_file)
    unique_exp_pairs = []
    seen_exp_pairs = set()
    for pair in exp_pairs:
        sequence_pair = pair[:2]
        if sequence_pair not in seen_exp_pairs:
            seen_exp_pairs.add(sequence_pair)
            unique_exp_pairs.append(sequence_pair)
    seen_exp_pairs.clear()
    unique_pair_count = len(unique_exp_pairs)
    # Group distinct pairs by R1 so a repeated experimental R1 is checked
    # against the controls only once, then each associated R2 is tested.
    experimental_r2_by_r1 = {}
    for exp_r1, exp_r2 in unique_exp_pairs:
        experimental_r2_by_r1.setdefault(exp_r1, []).append(exp_r2)
    unique_exp_r1_groups = list(experimental_r2_by_r1.items())
    del experimental_r2_by_r1
    del unique_exp_pairs
    print(
        "Loaded {:,} read pairs; reduced to {:,} distinct pairs and {:,} distinct R1 groups.".format(
            len(exp_pairs),
            unique_pair_count,
            len(unique_exp_r1_groups)
        ),
        flush=True
    )

    # Build each length-compatible R1 list once per sample, not once per chunk.
    # Every chunk reuses these references instead of repeatedly rebuilding
    # million-entry candidate lists for the same edit-distance cutoff.
    query_length_ranges = {}
    for exp_r1, _ in unique_exp_r1_groups:
        max_diff_r1 = int(len(exp_r1) * threshold)
        if max_diff_r1 not in query_length_ranges:
            query_length_ranges[max_diff_r1] = [len(exp_r1), len(exp_r1)]
        else:
            query_length_ranges[max_diff_r1][0] = min(
                query_length_ranges[max_diff_r1][0], len(exp_r1)
            )
            query_length_ranges[max_diff_r1][1] = max(
                query_length_ranges[max_diff_r1][1], len(exp_r1)
            )

    neg_r1_by_length = neg_pairs[1]
    control_r1_by_cutoff = {}
    for max_diff_r1, (min_query_length, max_query_length) in query_length_ranges.items():
        min_control_length = min_query_length - max_diff_r1
        max_control_length = max_query_length + max_diff_r1
        control_r1_by_cutoff[max_diff_r1] = [
            neg_r1
            for neg_r1_length, r1_sequences in neg_r1_by_length.items()
            if min_control_length <= neg_r1_length <= max_control_length
            for neg_r1 in r1_sequences
        ]
    
    # Slice the distinct R1 groups into consecutive work chunks.
    number_of_chunks = (
        len(unique_exp_r1_groups) + chunk_size - 1
    ) // chunk_size
    passing_pairs = []
    for chunk_number in range(number_of_chunks):
        start = chunk_number * chunk_size
        chunk = unique_exp_r1_groups[start:start + chunk_size]
        passing_pairs.extend(
            filter_chunk_chunk(
                chunk,
                neg_pairs,
                control_r1_by_cutoff=control_r1_by_cutoff
            )
        )
        completed_chunks = chunk_number + 1
        print(
            "Filtered {}/{} distinct-R1 chunks.".format(
                completed_chunks, number_of_chunks
            ),
            flush=True
        )
    
    # Expand passing unique pairs back to original input order and multiplicity,
    # so deduplication changes work only, not output records.
    passing_unique_pairs = set(passing_pairs)
    return [
        pair for pair in exp_pairs
        if pair[:2] in passing_unique_pairs
    ]


def write_filtered_output(filtered_pairs, r1_out_file, r2_out_file):
    """
    Write the filtered R1 and R2 sequences to separate compressed FASTA files.
    
    Args:
        filtered_pairs (list): Filtered pairs [(R1, R2, junction_probe), ...].
        r1_out_file (str): Path to the output R1 filtered FASTA file.
        r2_out_file (str): Path to the output R2 filtered FASTA file.
    """
    # Give each R1/R2 pair the same generated ID and retain its raw junction
    # probe on R1 for Stage A's transcript-based adaptor classification.
    filtered_r1 = (
        SeqIO.SeqRecord(
            Seq(r1),
            id=f"UNIQUE_filtered_{idx}",
            description=f"junction_probe={junction_probe}",
        )
        for idx, (r1, r2, junction_probe) in enumerate(filtered_pairs)
    )
    filtered_r2 = (SeqIO.SeqRecord(Seq(r2), id=f"UNIQUE_filtered_{idx}", description="") 
                   for idx, (r1, r2, junction_probe) in enumerate(filtered_pairs))
    
    # Open compressed text outputs. "wt" truncates pre-existing files with the
    # same names. FASTA stores the sequence and identifier, but not qualities.
    with gzip.open(r1_out_file, "wt") as r1_handle, gzip.open(r2_out_file, "wt") as r2_handle:
        SeqIO.write(filtered_r1, r1_handle, "fasta")
        SeqIO.write(filtered_r2, r2_handle, "fasta")


def filtered_output_pair_is_complete(r1_out_file, r2_out_file):
    """Check paired FASTA structure, not provenance or expected record count."""
    if not (os.path.isfile(r1_out_file) and os.path.isfile(r2_out_file)):
        return False

    try:
        with gzip.open(r1_out_file, "rt") as r1_handle, \
             gzip.open(r2_out_file, "rt") as r2_handle:
            r1_records = SeqIO.parse(r1_handle, "fasta")
            r2_records = SeqIO.parse(r2_handle, "fasta")
            for record_number, (r1_record, r2_record) in enumerate(
                zip_longest(r1_records, r2_records), 0
            ):
                if r1_record is None or r2_record is None:
                    return False
                expected_id = "UNIQUE_filtered_{}".format(record_number)
                if r1_record.id != expected_id or r2_record.id != expected_id:
                    return False
                if "junction_probe=" not in r1_record.description:
                    return False
    except (EOFError, OSError, ValueError):
        return False

    return True


def main(resume=False):
    """
    Load negative controls, then filter each configured experimental pair.
    """
    # Each tuple names the matching R1 and R2 files for one BSA control.
    neg_control_files = [
        ("CCG_BSA_r1_R1_trim.fastq.gz", "CCG_BSA_r1_R2_trim.fastq.gz"),
        ("CAA_BSA_r2_R1_trim.fastq.gz", "CAA_BSA_r2_R2_trim.fastq.gz"),
        ("CAG_BSA_r3_R1_trim.fastq.gz", "CAG_BSA_r3_R2_trim.fastq.gz"),
    ]

    # The 6 experimental sample pairs. Controls and unassigned reads are not
    # part of this list.
    experimental_files = [
        ("AAA_TOPP2_SL2_r1_R1_trim.fastq.gz", "AAA_TOPP2_SL2_r1_R2_trim.fastq.gz"),
        ("AAG_TOPP2_SL2_r2_R1_trim.fastq.gz", "AAG_TOPP2_SL2_r2_R2_trim.fastq.gz"),
        ("ACA_TOPP2_SL2_r3_R1_trim.fastq.gz", "ACA_TOPP2_SL2_r3_R2_trim.fastq.gz"),
        ("CCA_TOPP2_SL1_r1_R1_trim.fastq.gz", "CCA_TOPP2_SL1_r1_R2_trim.fastq.gz"),
        ("CGC_TOPP2_SL1_r2_R1_trim.fastq.gz", "CGC_TOPP2_SL1_r2_R2_trim.fastq.gz"),
        ("CGA_TOPP2_SL1_r3_R1_trim.fastq.gz", "CGA_TOPP2_SL1_r3_R2_trim.fastq.gz"),
        # Add additional experimental files here...
    ]

    # Validate the complete input set before spending time loading controls or
    # writing any sample output. Continuing with a missing control or sample
    # would make the results incomplete while looking like a successful run.
    required_files = []
    for r1_file, r2_file in neg_control_files:
        required_files.extend((
            os.path.join(neg_control_dir_r1, r1_file),
            os.path.join(neg_control_dir_r2, r2_file),
        ))
    for r1_file, r2_file in experimental_files:
        required_files.extend((
            os.path.join(input_dir_r1, r1_file),
            os.path.join(input_dir_r2, r2_file),
        ))
    unavailable_files = [
        path for path in required_files
        if not os.path.isfile(path) or not os.access(path, os.R_OK)
    ]
    if unavailable_files:
        raise FileNotFoundError(
            "Required trimmed FASTQ files are missing or unreadable:\n{}".format(
                "\n".join(unavailable_files)
            )
        )
    if not os.access(output_dir, os.W_OK):
        raise PermissionError("Output directory is not writable: {}".format(output_dir))

    # Pool the three validated negative-control samples into one comparison set.
    neg_pairs = []
    print("Loading negative control pairs...", flush=True)
    for r1_file, r2_file in neg_control_files:
        neg_control_r1 = os.path.join(neg_control_dir_r1, r1_file)
        neg_control_r2 = os.path.join(neg_control_dir_r2, r2_file)
        neg_pairs.extend(
            (r1, r2)
            for r1, r2, _ in load_trimmed_pairs(
                neg_control_r1, neg_control_r2
            )
        )
    if not neg_pairs:
        raise ValueError("No BSA negative-control read pairs were loaded.")
    print(f"Loaded {len(neg_pairs)} total negative control pairs.", flush=True)

    # Duplicate control pairs do not change whether a pair matches at least
    # one control, so retain one copy to avoid redundant distance calculations.
    unique_neg_pairs = []
    seen_neg_pairs = set()
    for pair in neg_pairs:
        if pair not in seen_neg_pairs:
            seen_neg_pairs.add(pair)
            unique_neg_pairs.append(pair)
    print(f"Comparing against {len(unique_neg_pairs)} distinct control pairs.", flush=True)
    seen_neg_pairs.clear()
    neg_pair_groups = group_negative_pairs(unique_neg_pairs)
    del unique_neg_pairs
    del neg_pairs

    # Process one experimental sample pair at a time.
    for exp_r1_file, exp_r2_file in experimental_files:
        r1_path = os.path.join(input_dir_r1, exp_r1_file)
        r2_path = os.path.join(input_dir_r2, exp_r2_file)

        # Derive output paths before filtering so a restarted SLURM job can
        # skip pairs that were fully written by an earlier attempt.
        fastq_suffix = ".fastq.gz"
        filtered_r1_name = exp_r1_file[:-len(fastq_suffix)] + ".fasta.gz"
        filtered_r2_name = exp_r2_file[:-len(fastq_suffix)] + ".fasta.gz"
        filtered_r1_out = os.path.join(output_dir, f"UNIQUE_filtered_{filtered_r1_name}")
        filtered_r2_out = os.path.join(output_dir, f"UNIQUE_filtered_{filtered_r2_name}")

        if resume and filtered_output_pair_is_complete(
            filtered_r1_out, filtered_r2_out
        ):
            print(
                "Skipping completed sample outputs: {} / {}".format(
                    filtered_r1_out, filtered_r2_out
                ),
                flush=True
            )
            continue

        print(f"Processing experimental file pair: {exp_r1_file} / {exp_r2_file}", flush=True)
        filtered_pairs = process_experiment_and_filter(r1_path, r2_path, neg_pair_groups)
        write_filtered_output(filtered_pairs, filtered_r1_out, filtered_r2_out)
        print(f"Filtered data written to: {filtered_r1_out} and {filtered_r2_out}", flush=True)
        print("Retained {:,} read pairs.".format(len(filtered_pairs)), flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Filter trimmed experimental read pairs against BSA controls."
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="skip samples with complete existing paired FASTA outputs"
    )
    main(resume=parser.parse_args().resume)

"""
Job ID: 39618575
Compute host: rome001
Started: Tue Dec 15 17:30:07 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
NumPy: 1.19.5
RapidFuzz: 2.11.1
Loading negative control pairs...
Loaded 4460991 total negative control pairs.
Comparing against 1282270 distinct control pairs.
Processing experimental file pair: AAA_TOPP2_SL2_r1_R1_trim.fastq.gz / AAA_TOPP2_SL2_r1_R2_trim.fastq.gz
Loaded 777,672 read pairs; reduced to 267,412 distinct pairs and 166,179 distinct R1 groups.
Filtered 1/17 distinct-R1 chunks.
Filtered 2/17 distinct-R1 chunks.
Filtered 3/17 distinct-R1 chunks.
Filtered 4/17 distinct-R1 chunks.
Filtered 5/17 distinct-R1 chunks.
Filtered 6/17 distinct-R1 chunks.
Filtered 7/17 distinct-R1 chunks.
Filtered 8/17 distinct-R1 chunks.
Filtered 9/17 distinct-R1 chunks.
Filtered 10/17 distinct-R1 chunks.
Filtered 11/17 distinct-R1 chunks.
Filtered 12/17 distinct-R1 chunks.
Filtered 13/17 distinct-R1 chunks.
Filtered 14/17 distinct-R1 chunks.
Filtered 15/17 distinct-R1 chunks.
Filtered 16/17 distinct-R1 chunks.
Filtered 17/17 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAA_TOPP2_SL2_r1_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAA_TOPP2_SL2_r1_R2_trim.fasta.gz
Retained 78,977 read pairs.
Processing experimental file pair: AAG_TOPP2_SL2_r2_R1_trim.fastq.gz / AAG_TOPP2_SL2_r2_R2_trim.fastq.gz
Loaded 981,447 read pairs; reduced to 340,239 distinct pairs and 194,773 distinct R1 groups.
Filtered 1/20 distinct-R1 chunks.
Filtered 2/20 distinct-R1 chunks.
Filtered 3/20 distinct-R1 chunks.
Filtered 4/20 distinct-R1 chunks.
Filtered 5/20 distinct-R1 chunks.
Filtered 6/20 distinct-R1 chunks.
Filtered 7/20 distinct-R1 chunks.
Filtered 8/20 distinct-R1 chunks.
Filtered 9/20 distinct-R1 chunks.
Filtered 10/20 distinct-R1 chunks.
Filtered 11/20 distinct-R1 chunks.
Filtered 12/20 distinct-R1 chunks.
Filtered 13/20 distinct-R1 chunks.
Filtered 14/20 distinct-R1 chunks.
Filtered 15/20 distinct-R1 chunks.
Filtered 16/20 distinct-R1 chunks.
Filtered 17/20 distinct-R1 chunks.
Filtered 18/20 distinct-R1 chunks.
Filtered 19/20 distinct-R1 chunks.
Filtered 20/20 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAG_TOPP2_SL2_r2_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAG_TOPP2_SL2_r2_R2_trim.fasta.gz
Retained 127,432 read pairs.
Processing experimental file pair: ACA_TOPP2_SL2_r3_R1_trim.fastq.gz / ACA_TOPP2_SL2_r3_R2_trim.fastq.gz
Loaded 700,684 read pairs; reduced to 284,748 distinct pairs and 196,305 distinct R1 groups.
Filtered 1/20 distinct-R1 chunks.
Filtered 2/20 distinct-R1 chunks.
Filtered 3/20 distinct-R1 chunks.
Filtered 4/20 distinct-R1 chunks.
Filtered 5/20 distinct-R1 chunks.
Filtered 6/20 distinct-R1 chunks.
Filtered 7/20 distinct-R1 chunks.
Filtered 8/20 distinct-R1 chunks.
Filtered 9/20 distinct-R1 chunks.
Filtered 10/20 distinct-R1 chunks.
Filtered 11/20 distinct-R1 chunks.
Filtered 12/20 distinct-R1 chunks.
Filtered 13/20 distinct-R1 chunks.
Filtered 14/20 distinct-R1 chunks.
Filtered 15/20 distinct-R1 chunks.
Filtered 16/20 distinct-R1 chunks.
Filtered 17/20 distinct-R1 chunks.
Filtered 18/20 distinct-R1 chunks.
Filtered 19/20 distinct-R1 chunks.
Filtered 20/20 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_ACA_TOPP2_SL2_r3_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_ACA_TOPP2_SL2_r3_R2_trim.fasta.gz
Retained 92,071 read pairs.
Processing experimental file pair: CCA_TOPP2_SL1_r1_R1_trim.fastq.gz / CCA_TOPP2_SL1_r1_R2_trim.fastq.gz
Loaded 1,147,007 read pairs; reduced to 110,034 distinct pairs and 69,467 distinct R1 groups.
Filtered 1/7 distinct-R1 chunks.
Filtered 2/7 distinct-R1 chunks.
Filtered 3/7 distinct-R1 chunks.
Filtered 4/7 distinct-R1 chunks.
Filtered 5/7 distinct-R1 chunks.
Filtered 6/7 distinct-R1 chunks.
Filtered 7/7 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CCA_TOPP2_SL1_r1_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CCA_TOPP2_SL1_r1_R2_trim.fasta.gz
Retained 43,542 read pairs.
Processing experimental file pair: CGC_TOPP2_SL1_r2_R1_trim.fastq.gz / CGC_TOPP2_SL1_r2_R2_trim.fastq.gz
Loaded 1,709,819 read pairs; reduced to 153,431 distinct pairs and 93,078 distinct R1 groups.
Filtered 1/10 distinct-R1 chunks.
Filtered 2/10 distinct-R1 chunks.
Filtered 3/10 distinct-R1 chunks.
Filtered 4/10 distinct-R1 chunks.
Filtered 5/10 distinct-R1 chunks.
Filtered 6/10 distinct-R1 chunks.
Filtered 7/10 distinct-R1 chunks.
Filtered 8/10 distinct-R1 chunks.
Filtered 9/10 distinct-R1 chunks.
Filtered 10/10 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGC_TOPP2_SL1_r2_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGC_TOPP2_SL1_r2_R2_trim.fasta.gz
Retained 55,317 read pairs.
Processing experimental file pair: CGA_TOPP2_SL1_r3_R1_trim.fastq.gz / CGA_TOPP2_SL1_r3_R2_trim.fastq.gz
Loaded 1,440,616 read pairs; reduced to 67,507 distinct pairs and 42,984 distinct R1 groups.
Filtered 1/5 distinct-R1 chunks.
Filtered 2/5 distinct-R1 chunks.
Filtered 3/5 distinct-R1 chunks.
Filtered 4/5 distinct-R1 chunks.
Filtered 5/5 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGA_TOPP2_SL1_r3_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGA_TOPP2_SL1_r3_R2_trim.fasta.gz
Retained 20,117 read pairs.
Completed: Wed Dec 16 04:15:59 EST 2026


Job ID: 39581359
Compute host: rome039
Started: Fri Dec 11 18:11:18 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
NumPy: 1.19.5
RapidFuzz: 2.11.1
Loading negative control pairs...
Loaded 4460991 total negative control pairs.
Comparing against 1287292 distinct control pairs.
Processing experimental file pair: AAA_TOPP2_SL2_r1_R1_trim.fastq.gz / AAA_TOPP2_SL2_r1_R2_trim.fastq.gz
Loaded 777,672 read pairs; reduced to 263,522 distinct pairs and 158,139 distinct R1 groups.
Filtered 1/16 distinct-R1 chunks.
Filtered 2/16 distinct-R1 chunks.
Filtered 3/16 distinct-R1 chunks.
Filtered 4/16 distinct-R1 chunks.
Filtered 5/16 distinct-R1 chunks.
Filtered 6/16 distinct-R1 chunks.
Filtered 7/16 distinct-R1 chunks.
Filtered 8/16 distinct-R1 chunks.
Filtered 9/16 distinct-R1 chunks.
Filtered 10/16 distinct-R1 chunks.
Filtered 11/16 distinct-R1 chunks.
Filtered 12/16 distinct-R1 chunks.
Filtered 13/16 distinct-R1 chunks.
Filtered 14/16 distinct-R1 chunks.
Filtered 15/16 distinct-R1 chunks.
Filtered 16/16 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAA_TOPP2_SL2_r1_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAA_TOPP2_SL2_r1_R2_trim.fasta.gz
Retained 76,443 read pairs.
Processing experimental file pair: AAG_TOPP2_SL2_r2_R1_trim.fastq.gz / AAG_TOPP2_SL2_r2_R2_trim.fastq.gz
Loaded 981,447 read pairs; reduced to 331,767 distinct pairs and 176,636 distinct R1 groups.
Filtered 1/18 distinct-R1 chunks.
Filtered 2/18 distinct-R1 chunks.
Filtered 3/18 distinct-R1 chunks.
Filtered 4/18 distinct-R1 chunks.
Filtered 5/18 distinct-R1 chunks.
Filtered 6/18 distinct-R1 chunks.
Filtered 7/18 distinct-R1 chunks.
Filtered 8/18 distinct-R1 chunks.
Filtered 9/18 distinct-R1 chunks.
Filtered 10/18 distinct-R1 chunks.
Filtered 11/18 distinct-R1 chunks.
Filtered 12/18 distinct-R1 chunks.
Filtered 13/18 distinct-R1 chunks.
Filtered 14/18 distinct-R1 chunks.
Filtered 15/18 distinct-R1 chunks.
Filtered 16/18 distinct-R1 chunks.
Filtered 17/18 distinct-R1 chunks.
Filtered 18/18 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAG_TOPP2_SL2_r2_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAG_TOPP2_SL2_r2_R2_trim.fasta.gz
Retained 115,780 read pairs.
Processing experimental file pair: ACA_TOPP2_SL2_r3_R1_trim.fastq.gz / ACA_TOPP2_SL2_r3_R2_trim.fastq.gz
Loaded 700,684 read pairs; reduced to 281,337 distinct pairs and 182,826 distinct R1 groups.
Filtered 1/19 distinct-R1 chunks.
Filtered 2/19 distinct-R1 chunks.
Filtered 3/19 distinct-R1 chunks.
Filtered 4/19 distinct-R1 chunks.
Filtered 5/19 distinct-R1 chunks.
Filtered 6/19 distinct-R1 chunks.
Filtered 7/19 distinct-R1 chunks.
Filtered 8/19 distinct-R1 chunks.
Filtered 9/19 distinct-R1 chunks.
Filtered 10/19 distinct-R1 chunks.
Filtered 11/19 distinct-R1 chunks.
Filtered 12/19 distinct-R1 chunks.
Filtered 13/19 distinct-R1 chunks.
Filtered 14/19 distinct-R1 chunks.
Filtered 15/19 distinct-R1 chunks.
Filtered 16/19 distinct-R1 chunks.
Filtered 17/19 distinct-R1 chunks.
Filtered 18/19 distinct-R1 chunks.
Filtered 19/19 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_ACA_TOPP2_SL2_r3_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_ACA_TOPP2_SL2_r3_R2_trim.fasta.gz
Retained 85,399 read pairs.
Processing experimental file pair: CCA_TOPP2_SL1_r1_R1_trim.fastq.gz / CCA_TOPP2_SL1_r1_R2_trim.fastq.gz
Loaded 1,147,007 read pairs; reduced to 112,598 distinct pairs and 67,467 distinct R1 groups.
Filtered 1/7 distinct-R1 chunks.
Filtered 2/7 distinct-R1 chunks.
Filtered 3/7 distinct-R1 chunks.
Filtered 4/7 distinct-R1 chunks.
Filtered 5/7 distinct-R1 chunks.
Filtered 6/7 distinct-R1 chunks.
Filtered 7/7 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CCA_TOPP2_SL1_r1_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CCA_TOPP2_SL1_r1_R2_trim.fasta.gz
Retained 42,789 read pairs.
Processing experimental file pair: CGC_TOPP2_SL1_r2_R1_trim.fastq.gz / CGC_TOPP2_SL1_r2_R2_trim.fastq.gz
Loaded 1,709,819 read pairs; reduced to 156,746 distinct pairs and 90,325 distinct R1 groups.
Filtered 1/10 distinct-R1 chunks.
Filtered 2/10 distinct-R1 chunks.
Filtered 3/10 distinct-R1 chunks.
Filtered 4/10 distinct-R1 chunks.
Filtered 5/10 distinct-R1 chunks.
Filtered 6/10 distinct-R1 chunks.
Filtered 7/10 distinct-R1 chunks.
Filtered 8/10 distinct-R1 chunks.
Filtered 9/10 distinct-R1 chunks.
Filtered 10/10 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGC_TOPP2_SL1_r2_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGC_TOPP2_SL1_r2_R2_trim.fasta.gz
Retained 54,031 read pairs.
Processing experimental file pair: CGA_TOPP2_SL1_r3_R1_trim.fastq.gz / CGA_TOPP2_SL1_r3_R2_trim.fastq.gz
Loaded 1,440,616 read pairs; reduced to 70,926 distinct pairs and 41,267 distinct R1 groups.
Filtered 1/5 distinct-R1 chunks.
Filtered 2/5 distinct-R1 chunks.
Filtered 3/5 distinct-R1 chunks.
Filtered 4/5 distinct-R1 chunks.
Filtered 5/5 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGA_TOPP2_SL1_r3_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGA_TOPP2_SL1_r3_R2_trim.fasta.gz
Retained 19,283 read pairs.
Completed: Sat Dec 12 03:00:43 EST 2026



Job ID: 39577648
Compute host: rome012
Started: Thu Dec 10 18:17:12 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
NumPy: 1.19.5
RapidFuzz: 2.11.1
Loading negative control pairs...
Loaded 4460991 total negative control pairs.
Comparing against 1287292 distinct control pairs.
Processing experimental file pair: AAA_TOPP2_SL2_r1_R1_trim.fastq.gz / AAA_TOPP2_SL2_r1_R2_trim.fastq.gz
Loaded 777,672 read pairs; reduced to 263,522 distinct pairs and 158,139 distinct R1 groups.
Filtered 1/16 distinct-R1 chunks.
Filtered 2/16 distinct-R1 chunks.
Filtered 3/16 distinct-R1 chunks.
Filtered 4/16 distinct-R1 chunks.
Filtered 5/16 distinct-R1 chunks.
Filtered 6/16 distinct-R1 chunks.
Filtered 7/16 distinct-R1 chunks.
Filtered 8/16 distinct-R1 chunks.
Filtered 9/16 distinct-R1 chunks.
Filtered 10/16 distinct-R1 chunks.
Filtered 11/16 distinct-R1 chunks.
Filtered 12/16 distinct-R1 chunks.
Filtered 13/16 distinct-R1 chunks.
Filtered 14/16 distinct-R1 chunks.
Filtered 15/16 distinct-R1 chunks.
Filtered 16/16 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAA_TOPP2_SL2_r1_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAA_TOPP2_SL2_r1_R2_trim.fasta.gz
Retained 76,443 read pairs.
Processing experimental file pair: AAG_TOPP2_SL2_r2_R1_trim.fastq.gz / AAG_TOPP2_SL2_r2_R2_trim.fastq.gz
Loaded 981,447 read pairs; reduced to 331,767 distinct pairs and 176,636 distinct R1 groups.
Filtered 1/18 distinct-R1 chunks.
Filtered 2/18 distinct-R1 chunks.
Filtered 3/18 distinct-R1 chunks.
Filtered 4/18 distinct-R1 chunks.
Filtered 5/18 distinct-R1 chunks.
Filtered 6/18 distinct-R1 chunks.
Filtered 7/18 distinct-R1 chunks.
Filtered 8/18 distinct-R1 chunks.
Filtered 9/18 distinct-R1 chunks.
Filtered 10/18 distinct-R1 chunks.
Filtered 11/18 distinct-R1 chunks.
Filtered 12/18 distinct-R1 chunks.
Filtered 13/18 distinct-R1 chunks.
Filtered 14/18 distinct-R1 chunks.
Filtered 15/18 distinct-R1 chunks.
Filtered 16/18 distinct-R1 chunks.
Filtered 17/18 distinct-R1 chunks.
Filtered 18/18 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAG_TOPP2_SL2_r2_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_AAG_TOPP2_SL2_r2_R2_trim.fasta.gz
Retained 115,780 read pairs.
Processing experimental file pair: ACA_TOPP2_SL2_r3_R1_trim.fastq.gz / ACA_TOPP2_SL2_r3_R2_trim.fastq.gz
Loaded 700,684 read pairs; reduced to 281,337 distinct pairs and 182,826 distinct R1 groups.
Filtered 1/19 distinct-R1 chunks.
Filtered 2/19 distinct-R1 chunks.
Filtered 3/19 distinct-R1 chunks.
Filtered 4/19 distinct-R1 chunks.
Filtered 5/19 distinct-R1 chunks.
Filtered 6/19 distinct-R1 chunks.
Filtered 7/19 distinct-R1 chunks.
Filtered 8/19 distinct-R1 chunks.
Filtered 9/19 distinct-R1 chunks.
Filtered 10/19 distinct-R1 chunks.
Filtered 11/19 distinct-R1 chunks.
Filtered 12/19 distinct-R1 chunks.
Filtered 13/19 distinct-R1 chunks.
Filtered 14/19 distinct-R1 chunks.
Filtered 15/19 distinct-R1 chunks.
Filtered 16/19 distinct-R1 chunks.
Filtered 17/19 distinct-R1 chunks.
Filtered 18/19 distinct-R1 chunks.
Filtered 19/19 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_ACA_TOPP2_SL2_r3_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_ACA_TOPP2_SL2_r3_R2_trim.fasta.gz
Retained 85,399 read pairs.
Processing experimental file pair: CCA_TOPP2_SL1_r1_R1_trim.fastq.gz / CCA_TOPP2_SL1_r1_R2_trim.fastq.gz
Loaded 1,147,007 read pairs; reduced to 112,598 distinct pairs and 67,467 distinct R1 groups.
Filtered 1/7 distinct-R1 chunks.
Filtered 2/7 distinct-R1 chunks.
Filtered 3/7 distinct-R1 chunks.
Filtered 4/7 distinct-R1 chunks.
Filtered 5/7 distinct-R1 chunks.
Filtered 6/7 distinct-R1 chunks.
Filtered 7/7 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CCA_TOPP2_SL1_r1_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CCA_TOPP2_SL1_r1_R2_trim.fasta.gz
Retained 42,789 read pairs.
Processing experimental file pair: CGC_TOPP2_SL1_r2_R1_trim.fastq.gz / CGC_TOPP2_SL1_r2_R2_trim.fastq.gz
Loaded 1,709,819 read pairs; reduced to 156,746 distinct pairs and 90,325 distinct R1 groups.
Filtered 1/10 distinct-R1 chunks.
Filtered 2/10 distinct-R1 chunks.
Filtered 3/10 distinct-R1 chunks.
Filtered 4/10 distinct-R1 chunks.
Filtered 5/10 distinct-R1 chunks.
Filtered 6/10 distinct-R1 chunks.
Filtered 7/10 distinct-R1 chunks.
Filtered 8/10 distinct-R1 chunks.
Filtered 9/10 distinct-R1 chunks.
Filtered 10/10 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGC_TOPP2_SL1_r2_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGC_TOPP2_SL1_r2_R2_trim.fasta.gz
Retained 54,031 read pairs.
Processing experimental file pair: CGA_TOPP2_SL1_r3_R1_trim.fastq.gz / CGA_TOPP2_SL1_r3_R2_trim.fastq.gz
Loaded 1,440,616 read pairs; reduced to 70,926 distinct pairs and 41,267 distinct R1 groups.
Filtered 1/5 distinct-R1 chunks.
Filtered 2/5 distinct-R1 chunks.
Filtered 3/5 distinct-R1 chunks.
Filtered 4/5 distinct-R1 chunks.
Filtered 5/5 distinct-R1 chunks.
Filtered data written to: /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGA_TOPP2_SL1_r3_R1_trim.fasta.gz and /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA/UNIQUE_filtered_CGA_TOPP2_SL1_r3_R2_trim.fasta.gz
Retained 19,283 read pairs.
Completed: Fri Dec 11 04:15:05 EST 2026
"""