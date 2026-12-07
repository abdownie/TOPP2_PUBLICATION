"""
R1 read trimming workflow RUN THIS STEPTWO SCRIPT FIRST, TWO MORE AFTER THIS ONE.
=========================

This program reads the 9 named, gzip-compressed R1 sample files produced by
STEPONE. It does not read R2, combine mates, or process STEPONE's unassigned
reads. Each input is processed independently.

For each R1 record, the program:
1. Parses the FASTQ sequence and its Phred quality scores.
2. Removes the fixed-length 5-prime prefix configured below. The prefix is
   assumed to contain a two-base read marker, a three-base barcode, and the
   constant sequence; the program does not check that those bases match.
3. If the remaining sequence starts with "AAGC" (directional cloning adaptor),
   removes those four bases.
   Otherwise, prepends "AATTC" (cloned into a cDNA native EcoRI site) and 
   assigns quality score 0 to those inserted bases.
4. At the three prime end of the R1 reads, the program removes the first 
   occurrence of "AAGCTTG" and everything after it, if found.
5. Writes the trimmed record, preserving the remaining quality scores.
6. Writes a companion R1 record with the viral coat-protein start segment
   retained before the same trimmed sequence. The existing trimmed output is
   unchanged and remains the input used by the STEPTWO BSA filter.

Outputs are written beside this script:
- One gzip-compressed *_R1_trim.fastq.gz file for each successfully processed
  input sample.
- One gzip-compressed *_R1_trim_with_virus.fastq.gz companion per sample,
  containing the viral translation-start segment and the trimmed R1 sequence.
- One *_R1_validation.csv per sample, containing the first 100 record IDs and
  their before, trimmed, and virus-retained sequences (not a complete
  per-read validation report).
- processing_log.txt, containing each worker's result and elapsed run time.

The program uses up to 18 worker processes and streams both FASTQ outputs to
limit per-sample memory use. `threshold` is defined below but is not used by
the current trimming logic.
"""

# `os` handles filesystem paths and creates the output directory.
import os
# `gzip` streams compressed inputs and writes compressed FASTQ outputs.
import gzip
# `csv` writes the small before/after sequence report for each sample.
import csv
# Biopython parses FASTQ records and represents sequences for FASTQ writing.
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
# `re` checks for the expected 5-prime adaptor at the start of the post-prefix
# sequence.
import re
# `time` measures the total wall-clock processing time.
import time
# Independent sample files are processed concurrently in separate processes.
from concurrent.futures import ProcessPoolExecutor

#Author: Pontius 11_17_2026

# --- Input and output locations ---
# The R1 FASTQs are the per-sample files created by STEPONE. This script uses
# only the listed R1 files; paired R2 files are not opened.
input_dir = "/scratch/adownie/TOPP2/STEPONE/TOPP2_BSA_demultiplexed/"
# Keep this output location aligned with the folder containing this script.
# `exist_ok=True` allows repeated runs to reuse the directory.
output_dir = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
os.makedirs(output_dir, exist_ok=True)
# Fail early rather than processing the inputs if results cannot be written.
if not os.access(output_dir, os.W_OK):
    raise PermissionError(f"Output directory is not writable: {output_dir}")
# Reserved for a future threshold-based filter. It is not referenced below.
threshold = 0.20

# Print a completion message for each worker and the final elapsed time.
verbose = True

# --- Sequence layout and trimming settings ---
# Number of fixed bases expected at the start of each R1 sequence:
# a two-base marker, a three-base barcode, and the constant prefix below.
# The current code uses the lengths to calculate the cut point; it does not
# validate the contents of the marker, barcode, or constant prefix.
PREFIX_START = "tc"  # 2bp prefix indicating read type
BARCODE_LENGTH = 3   # 3bp variable barcode for sample identification
# Include the viral segment in the full fixed prefix: the trimmed read removes
# it, while VIRUS_START_IN_READ below finds it to restore it in the companion.
CONSTANT_PREFIX = "GGAGCTGTCGTATTCCAGTCAGGTGTGATGCTCGGGGATCCGAATTC"
PREFIX_TOTAL_LENGTH = len(PREFIX_START) + BARCODE_LENGTH + len(CONSTANT_PREFIX)
VIRUS_TRANSLATION_START = "ATGCTCGGGGATCCGAATTC" #T7 virus coat protein start codon and downstream sequence encodes, MLGDPNS
# `.index()` searches inside CONSTANT_PREFIX; defining the motif above alone
# would not make it present there.
VIRUS_START_IN_READ = (
    len(PREFIX_START)
    + BARCODE_LENGTH
    + CONSTANT_PREFIX.index(VIRUS_TRANSLATION_START)
)
# Adaptor expected immediately after the fixed prefix. `re.match` anchors this
# check at the start of the remaining sequence.
ADAPTOR_PATTERN = "AAGC"

def trim_r1_5prime_adaptor(seq, qual):
    """Remove the fixed prefix and handle the expected adaptor just after it.

    The sequence and quality arrays are sliced in parallel so each retained
    base keeps its original quality. If the adaptor is absent, `AATTC` is
    prepended with synthetic Phred scores of 0 for those added bases.
    """
    # Reads too short to contain the assumed prefix cannot be trimmed by this
    # rule; they are represented as an empty sequence and empty quality list.
    if len(seq) < PREFIX_TOTAL_LENGTH:
        return "", []

    # Drop the same fixed number of bases from sequence and quality.
    trimmed_seq = seq[PREFIX_TOTAL_LENGTH:]
    trimmed_qual = qual[PREFIX_TOTAL_LENGTH:]

    # A matching adaptor is removed. Otherwise keep the rest of the sequence
    # but insert the fallback bases and matching low-quality scores.
    if len(trimmed_seq) < 4 or not re.match(ADAPTOR_PATTERN, trimmed_seq[:4]):
        return "AATTC" + trimmed_seq, [0] * len("AATTC") + trimmed_qual
    return trimmed_seq[4:], trimmed_qual[4:]


def trim_r1_3prime_aagcttgcgg(seq, qual):
    """Remove the first AAGCTTGCGG site and all sequence/quality after that site."""
    target = "AAGCTTGCGG"
    # `find` returns the earliest match, or -1 if the motif does not occur.
    idx = seq.find(target)
    if idx != -1:
        return seq[:idx], qual[:idx]
    return seq, qual


def comprehensive_trim_r1(r1_seq, r1_qual):
    """Apply the 5-prime operation first, then the 3-prime motif truncation."""
    trimmed_r1_seq, trimmed_r1_qual = trim_r1_5prime_adaptor(r1_seq, r1_qual)
    trimmed_r1_seq, trimmed_r1_qual = trim_r1_3prime_aagcttgcgg(trimmed_r1_seq, trimmed_r1_qual)
    return trimmed_r1_seq, trimmed_r1_qual


def comprehensive_trim_r1_with_virus(r1_seq, r1_qual):
    """Return the existing trimmed read and a companion retaining the viral start."""
    trimmed_seq, trimmed_qual = comprehensive_trim_r1(r1_seq, r1_qual)
    if len(r1_seq) < PREFIX_TOTAL_LENGTH:
        viral_seq, viral_qual = "", []
    else:
        viral_end = VIRUS_START_IN_READ + len(VIRUS_TRANSLATION_START)
        viral_seq = r1_seq[VIRUS_START_IN_READ:viral_end]
        viral_qual = r1_qual[VIRUS_START_IN_READ:viral_end]
        if len(viral_seq) != len(VIRUS_TRANSLATION_START):
            raise ValueError("R1 record is missing the expected viral translation-start segment.")
    return (
        trimmed_seq,
        trimmed_qual,
        viral_seq + trimmed_seq,
        viral_qual + trimmed_qual,
    )


def process_r1_file(exp_r1_file):
    """Trim one sample FASTQ and write both R1 variants and a sample report."""
    # Build paths for the input and the two sample-specific outputs.
    r1_path = os.path.join(input_dir, exp_r1_file)
    pair_name = os.path.basename(r1_path).split("_R1")[0]
    r1_validation_csv = os.path.join(output_dir, f"{pair_name}_R1_validation.csv")
    r1_trim_path = os.path.join(output_dir, f"{pair_name}_R1_trim.fastq.gz")
    r1_trim_with_virus_path = os.path.join(
        output_dir, f"{pair_name}_R1_trim_with_virus.fastq.gz"
    )

    # Missing names are reported as warnings rather than raised exceptions.
    # This lets the worker pool continue, but means the log must be checked.
    if not os.path.exists(r1_path):
        if verbose:
            print(f"Warning: File not found: {exp_r1_file}")
        return f"Warning: File not found: {exp_r1_file}"

    # Keep only 100 examples in memory; stream both outputs so the companion
    # does not double per-sample memory use.
    before_r1 = []
    temporary_trim_path = r1_trim_path + ".tmp"
    temporary_virus_path = r1_trim_with_virus_path + ".tmp"

    # Stream-decompress the FASTQ. SeqIO produces SeqRecord objects whose
    # `phred_quality` annotation stores the per-base quality scores.
    try:
        with gzip.open(r1_path, "rt") as r1_handle, \
             gzip.open(temporary_trim_path, "wt") as r1_out, \
             gzip.open(temporary_virus_path, "wt") as r1_virus_out:
            for i, r1 in enumerate(SeqIO.parse(r1_handle, "fastq")):
                if "phred_quality" not in r1.letter_annotations:
                    raise ValueError(f"Missing quality scores for record {r1.id}.")

                # Keep the original text/quality values before applying the rules.
                r1_seq_before = str(r1.seq)
                r1_qual_before = r1.letter_annotations["phred_quality"]

                (
                    trimmed_r1_seq,
                    trimmed_r1_qual,
                    viral_r1_seq,
                    viral_r1_qual,
                ) = comprehensive_trim_r1_with_virus(r1_seq_before, r1_qual_before)

                # Save representative examples for the CSV, not every read.
                if i < 100:
                    before_r1.append(
                        (r1.id, r1_seq_before, trimmed_r1_seq, viral_r1_seq)
                    )

                # Biopython requires clearing per-letter annotations before changing
                # sequence length. Reattach the matching quality scores afterward.
                r1.letter_annotations = {}
                r1.seq = Seq(trimmed_r1_seq)
                r1.letter_annotations["phred_quality"] = trimmed_r1_qual

                viral_record = SeqRecord(
                    Seq(viral_r1_seq),
                    id=r1.id,
                    name=r1.name,
                    description=r1.description,
                )
                viral_record.letter_annotations["phred_quality"] = viral_r1_qual
                SeqIO.write(r1, r1_out, "fastq")
                SeqIO.write(viral_record, r1_virus_out, "fastq")

        # Replace existing outputs only after the complete input has succeeded.
        os.replace(temporary_trim_path, r1_trim_path)
        os.replace(temporary_virus_path, r1_trim_with_virus_path)
    except Exception:
        for temporary_path in (temporary_trim_path, temporary_virus_path):
            if os.path.exists(temporary_path):
                os.remove(temporary_path)
        raise

    # Write a compact audit sample of the original and trimmed sequences.
    with open(r1_validation_csv, "w", newline="") as r1_val_out:
        writer = csv.writer(r1_val_out)
        writer.writerow(["ID", "Before", "After", "With_Virus"])
        writer.writerows(before_r1)

    if verbose:
        print(f"Completed processing: {exp_r1_file}")
    return f"Completed processing: {exp_r1_file}"

if __name__ == "__main__":
    # The input groups below are labels for logging/organization only; both
    # groups are sent through the same trimming function.
    neg_control_r1_files = [
        "CCG_BSA_r1_R1.fastq.gz",
        "CAA_BSA_r2_R1.fastq.gz",
        "CAG_BSA_r3_R1.fastq.gz",
    ]
    experimental_r1_files = [
        "CCA_TOPP2_SL1_r1_R1.fastq.gz",
        "CGC_TOPP2_SL1_r2_R1.fastq.gz",
        "CGA_TOPP2_SL1_r3_R1.fastq.gz",
        "AAA_TOPP2_SL2_r1_R1.fastq.gz",
        "AAG_TOPP2_SL2_r2_R1.fastq.gz",
        "ACA_TOPP2_SL2_r3_R1.fastq.gz",
    ]

    # Process these 9 STEPONE sample R1 files; unassigned_R1 is intentionally
    # not included in this list.
    all_r1_files = neg_control_r1_files + experimental_r1_files

    # The summary log is written after the worker tasks finish.
    log_path = os.path.join(output_dir, "processing_log.txt")

    start_time = time.time()

    # Independent files can be processed simultaneously. There are 9 tasks;
    # the pool will use at most 18 worker processes (typically one per task).
    # Each worker holds its full sample's trimmed records in memory.
    max_workers = 18  # Adjust workers as needed for optimal performance
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        # map preserves input order in the returned results.
        results = executor.map(process_r1_file, all_r1_files)

    # Exiting the `with` block waits for the workers to finish.
    elapsed_time = round(time.time() - start_time, 2)

    # Record one completion/warning message per sample and total elapsed time.
    with open(log_path, "w") as log_file:
        log_file.write(f"Processing started...\n")
        log_file.writelines([f"{result}\n" for result in results])
        log_file.write(f"Finished processing. Total time: {elapsed_time} seconds\n")

    if verbose:
        print(f"Finished processing. Total time: {elapsed_time} seconds")
