#!/usr/bin/env python3
"""
PAIRED R1/R2 TRIMMING - REQUIRED ENTRY POINT FOR THE TOPP2 BSA WORKFLOW
========================================================================

THIS PROGRAM IS TO BE RUN FIRST IN STEPTWO. IT WILL CALL BOTH R1_ AND 
R2_READ_TRIMMING_FUNCTION_TOPP2_BSA SCRIPTS.

PURPOSE
-------
This is the recommended entry point for trimming paired-end R1/R2 FASTQ files
in STEP TWO of the TOPP2 BSA workflow. It is the one STEP TWO script that a
user should call after STEP ONE has created the demultiplexed R1 and R2 files.
It coordinates the existing R1 and R2 trimming scripts so that the reads remain
synchronized throughout the complete operation.

REQUIRED SCRIPT SET
-------------------
This workflow requires all three of the following scripts:

1. PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py
   This top-level driver. It reads R1 and R2 together, validates each mate pair,
   calls the R1 and R2 trimming modules, combines their decisions, and writes
   paired output files.

2. A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/R1_READ_TRIMMING_FUNCTION.py
   This module contains the R1 trimming logic. This driver imports its
   `comprehensive_trim_r1_with_virus` function and uses that result for R1.

3. A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/R2_READ_TRIMMING_FUNCTION.py
   This module contains the R2 trimming logic. This driver imports its
   `comprehensive_trim_r2` function and uses that result for R2.

All three scripts must be present in their configured locations. However,
users normally need to call only this paired script. The R1 and R2 scripts
provide trimming functions and configuration; this driver supplies the pair-
level coordination that is missing when they are run independently.

IMPORTANT: Do not run the standalone R1 and R2 trimming scripts as separate
steps for this workflow. Running them independently can create R1 and R2
outputs with different numbers or identities of records. This paired driver
deliberately avoids that problem.

EXPECTED INPUT
--------------
After STEP ONE, input FASTQ files are read from:

    /scratch/adownie/TOPP2/STEPONE/TOPP2_BSA_demultiplexed/

For each sample, the paired names have the form:

    <sample>_R1.fastq.gz
    <sample>_R2.fastq.gz

The nine configured sample names are listed in the SAMPLES tuple below.

PAIR-SYNCHRONOUS LOGIC
----------------------
The key principle is to make every decision at the read-pair level:

1. R1 and R2 files are parsed together in record order.
2. Each conventional read identifier is normalized to remove `/1`, `/2`, or
   the Illumina CASAVA mate field.
3. If a record count differs or if the normalized R1/R2 identifiers do not
   match, processing stops with an error instead of publishing misaligned files.
4. The R1 function tries the required R1 trimming rules.
5. The R2 function tries the required R2 trimming rules.
6. If both mates succeed, both trimmed sequences and their quality scores are
   written to the normal trimmed output files.
7. If either mate fails, neither trimmed mate is retained. Both ORIGINAL input
   records, including original quality scores, are instead written together to
   the R1 and R2 UNFOUND directories.

This pair-level rule means that successful R1 and R2 output files always contain
the same number of records and correspond to the same read pair positions.

R2 THREE-PRIME BEHAVIOR
-----------------------
An R2 read that passes its required 5-prime match remains eligible even when
neither 3-prime marker is found. That existing R2 behavior is reported in the
validation CSV and processing log; it does not automatically quarantine the
R2 mate.

OUTPUTS
-------
Trimmed R1 FASTQs:
    A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/<sample>_R1_trim.fastq.gz

R1 reads trimmed with the virus translation prefix:
    A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/<sample>_R1_trim_with_virus.fastq.gz

Trimmed R2 FASTQs:
    A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/<sample>_R2_trim.fastq.gz

Unmatched mate pairs, written only from original input records:
    A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/UNFOUND/<sample>_R1_unfound.fastq.gz
    A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/UNFOUND/<sample>_R2_unfound.fastq.gz

The normal `<sample>_R1_trim.fastq.gz` and `<sample>_R2_trim.fastq.gz` filenames
match the input names expected by the downstream paired filtering script.

The validation CSV contains only the first 100 input pairs. Counts for every
pair are written to the processing log. For safety, final and report files are
first written to temporary files and published only after every input pair,
validation row, and output has completed successfully.

HOW TO RUN
----------
Submit the companion SLURM wrapper from a cluster login node:

    sbatch /scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/run_paired_read_trimming_TOPP2_BSA.slurm

The wrapper calls this script with:

    python3 PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py

For local testing or to run this script directly, from this directory use:

    python3 PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py

For interactive or cluster use, see the companion run_paired_read_trimming
TOPP2_BSA.slurm file for resource settings and environment-specific submission
instructions.
"""

import csv
import gzip
import os
import time
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from itertools import zip_longest

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA import (
    R1_READ_TRIMMING_FUNCTION as r1_trimming,
)
from A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA import (
    R2_READ_TRIMMING_FUNCTION as r2_trimming,
)


# --- User configuration ---
INPUT_DIR = "/scratch/adownie/TOPP2/STEPONE/TOPP2_BSA_demultiplexed/"
R1_OUTPUT_DIR = r1_trimming.output_dir
R2_OUTPUT_DIR = r2_trimming.output_dir
REPORT_DIR = os.path.dirname(os.path.abspath(__file__))
MAX_WORKERS = 9

# These are the nine paired samples used by the downstream BSA comparison.
# The unassigned FASTQ files are deliberately excluded.
SAMPLES = (
    "CCG_BSA_r1",
    "CAA_BSA_r2",
    "CAG_BSA_r3",
    "CCA_TOPP2_SL1_r1",
    "CGC_TOPP2_SL1_r2",
    "CGA_TOPP2_SL1_r3",
    "AAA_TOPP2_SL2_r1",
    "AAG_TOPP2_SL2_r2",
    "ACA_TOPP2_SL2_r3",
)


def normalized_read_id(record, expected_mate, input_path, record_number):
    """Return a read ID without a conventional mate marker.

    Both `/1` and `/2` suffixes and Illumina CASAVA mate fields are supported.
    A marker that identifies the wrong mate is rejected rather than ignored.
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


def record_with_sequence(record, sequence, qualities):
    """Build a FASTQ record with a trimmed sequence and matching qualities."""
    trimmed_record = SeqRecord(
        Seq(sequence),
        id=record.id,
        name=record.name,
        description=record.description,
    )
    trimmed_record.letter_annotations["phred_quality"] = list(qualities)
    return trimmed_record


def process_sample(sample):
    """Trim one sample pair and publish synchronized FASTQ outputs."""
    r1_input_path = os.path.join(INPUT_DIR, f"{sample}_R1.fastq.gz")
    r2_input_path = os.path.join(INPUT_DIR, f"{sample}_R2.fastq.gz")

    for input_path in (r1_input_path, r2_input_path):
        if not os.path.isfile(input_path) or os.path.getsize(input_path) == 0:
            raise FileNotFoundError(
                f"Required input FASTQ is missing or empty: {input_path}"
            )

    os.makedirs(R1_OUTPUT_DIR, exist_ok=True)
    os.makedirs(R2_OUTPUT_DIR, exist_ok=True)
    os.makedirs(REPORT_DIR, exist_ok=True)
    if not os.access(R1_OUTPUT_DIR, os.W_OK):
        raise PermissionError(f"Output directory is not writable: {R1_OUTPUT_DIR}")
    if not os.access(R2_OUTPUT_DIR, os.W_OK):
        raise PermissionError(f"Output directory is not writable: {R2_OUTPUT_DIR}")
    if not os.access(REPORT_DIR, os.W_OK):
        raise PermissionError(f"Report directory is not writable: {REPORT_DIR}")

    r1_unfound_dir = os.path.join(R1_OUTPUT_DIR, "UNFOUND")
    r2_unfound_dir = os.path.join(R2_OUTPUT_DIR, "UNFOUND")
    os.makedirs(r1_unfound_dir, exist_ok=True)
    os.makedirs(r2_unfound_dir, exist_ok=True)

    final_paths = {
        "r1_trim": os.path.join(R1_OUTPUT_DIR, f"{sample}_R1_trim.fastq.gz"),
        "r1_virus": os.path.join(
            R1_OUTPUT_DIR, f"{sample}_R1_trim_with_virus.fastq.gz"
        ),
        "r2_trim": os.path.join(R2_OUTPUT_DIR, f"{sample}_R2_trim.fastq.gz"),
        "r1_unfound": os.path.join(
            r1_unfound_dir, f"{sample}_R1_unfound.fastq.gz"
        ),
        "r2_unfound": os.path.join(
            r2_unfound_dir, f"{sample}_R2_unfound.fastq.gz"
        ),
        "validation": os.path.join(REPORT_DIR, f"{sample}_paired_validation.csv"),
    }
    temporary_paths = {
        key: path + ".tmp" for key, path in final_paths.items()
    }
    counts = {
        "input_pairs": 0,
        "paired_trimmed": 0,
        "paired_unfound": 0,
        "r1_unfound": 0,
        "r2_unfound": 0,
        "r2_three_prime_adaptor": 0,
        "r2_three_prime_ecori_fallback": 0,
        "r2_three_prime_not_found": 0,
    }

    try:
        with ExitStack() as stack:
            r1_handle = stack.enter_context(gzip.open(r1_input_path, "rt"))
            r2_handle = stack.enter_context(gzip.open(r2_input_path, "rt"))
            r1_trim_out = stack.enter_context(
                gzip.open(temporary_paths["r1_trim"], "wt")
            )
            r1_virus_out = stack.enter_context(
                gzip.open(temporary_paths["r1_virus"], "wt")
            )
            r2_trim_out = stack.enter_context(
                gzip.open(temporary_paths["r2_trim"], "wt")
            )
            r1_unfound_out = stack.enter_context(
                gzip.open(temporary_paths["r1_unfound"], "wt")
            )
            r2_unfound_out = stack.enter_context(
                gzip.open(temporary_paths["r2_unfound"], "wt")
            )
            validation_out = stack.enter_context(
                open(temporary_paths["validation"], "w", newline="")
            )
            validation_writer = csv.writer(validation_out)
            validation_writer.writerow(
                [
                    "ID",
                    "Pair_Status",
                    "R1_Status",
                    "R2_Status",
                    "R1_Before",
                    "R1_After",
                    "R1_With_Virus",
                    "R2_Before",
                    "R2_After",
                ]
            )

            r1_records = SeqIO.parse(r1_handle, "fastq")
            r2_records = SeqIO.parse(r2_handle, "fastq")
            for record_number, (r1_record, r2_record) in enumerate(
                zip_longest(r1_records, r2_records), 1
            ):
                if r1_record is None or r2_record is None:
                    ended_path = (
                        r1_input_path if r1_record is None else r2_input_path
                    )
                    raise ValueError(
                        "Paired FASTQ files have different record counts: {} "
                        "ended before pair {}.".format(ended_path, record_number)
                    )

                r1_id = normalized_read_id(
                    r1_record, "1", r1_input_path, record_number
                )
                r2_id = normalized_read_id(
                    r2_record, "2", r2_input_path, record_number
                )
                if r1_id != r2_id:
                    raise ValueError(
                        "R1/R2 identifiers do not match at pair {}: {!r} in {} "
                        "versus {!r} in {}.".format(
                            record_number,
                            r1_id,
                            r1_input_path,
                            r2_id,
                            r2_input_path,
                        )
                    )

                if "phred_quality" not in r1_record.letter_annotations:
                    raise ValueError(
                        f"Missing R1 quality scores for record {r1_record.id}."
                    )
                if "phred_quality" not in r2_record.letter_annotations:
                    raise ValueError(
                        f"Missing R2 quality scores for record {r2_record.id}."
                    )

                counts["input_pairs"] += 1
                r1_before = str(r1_record.seq)
                r2_before = str(r2_record.seq)
                r1_qualities = r1_record.letter_annotations["phred_quality"]
                r2_qualities = r2_record.letter_annotations["phred_quality"]

                r1_result = r1_trimming.comprehensive_trim_r1_with_virus(
                    r1_before, r1_qualities
                )
                r2_result = r2_trimming.comprehensive_trim_r2(
                    r2_before, r2_qualities
                )

                if r1_result is None:
                    r1_status = "UNFOUND_R1_REQUIRED_MOTIF"
                    counts["r1_unfound"] += 1
                else:
                    (
                        r1_trimmed,
                        r1_trimmed_qualities,
                        r1_with_virus,
                        r1_with_virus_qualities,
                    ) = r1_result
                    r1_status = "TRIMMED"

                if r2_result is None:
                    r2_status = "UNFOUND_5PRIME"
                    counts["r2_unfound"] += 1
                else:
                    r2_trimmed, r2_trimmed_qualities, r2_three_prime = r2_result
                    r2_status = f"TRIMMED_3PRIME_{r2_three_prime.upper()}"
                    counts[f"r2_three_prime_{r2_three_prime}"] += 1

                if r1_result is None or r2_result is None:
                    # Preserve both original records together. Do not retain
                    # one trimmed mate when its partner failed a required check.
                    SeqIO.write(r1_record, r1_unfound_out, "fastq")
                    SeqIO.write(r2_record, r2_unfound_out, "fastq")
                    counts["paired_unfound"] += 1
                    pair_status = "PAIRED_UNFOUND"
                    r1_after = ""
                    r1_virus_after = ""
                    r2_after = ""
                else:
                    SeqIO.write(
                        record_with_sequence(
                            r1_record, r1_trimmed, r1_trimmed_qualities
                        ),
                        r1_trim_out,
                        "fastq",
                    )
                    SeqIO.write(
                        record_with_sequence(
                            r1_record, r1_with_virus, r1_with_virus_qualities
                        ),
                        r1_virus_out,
                        "fastq",
                    )
                    SeqIO.write(
                        record_with_sequence(
                            r2_record, r2_trimmed, r2_trimmed_qualities
                        ),
                        r2_trim_out,
                        "fastq",
                    )
                    counts["paired_trimmed"] += 1
                    pair_status = "PAIRED_TRIMMED"
                    r1_after = r1_trimmed
                    r1_virus_after = r1_with_virus
                    r2_after = r2_trimmed

                if record_number <= 100:
                    validation_writer.writerow(
                        [
                            r1_id,
                            pair_status,
                            r1_status,
                            r2_status,
                            r1_before,
                            r1_after,
                            r1_virus_after,
                            r2_before,
                            r2_after,
                        ]
                    )

        # Publish only after both inputs have been completely parsed and every
        # temporary output has closed successfully.
        for key, final_path in final_paths.items():
            os.replace(temporary_paths[key], final_path)
    except Exception:
        for temporary_path in temporary_paths.values():
            if os.path.exists(temporary_path):
                os.remove(temporary_path)
        raise

    summary = (
        f"Completed {sample}: input_pairs={counts['input_pairs']}, "
        f"paired_trimmed={counts['paired_trimmed']}, "
        f"paired_unfound={counts['paired_unfound']}, "
        f"r1_unfound={counts['r1_unfound']}, "
        f"r2_unfound={counts['r2_unfound']}, "
        f"r2_three_prime_adaptor={counts['r2_three_prime_adaptor']}, "
        f"r2_three_prime_ecori_fallback="
        f"{counts['r2_three_prime_ecori_fallback']}, "
        f"r2_three_prime_not_found={counts['r2_three_prime_not_found']}"
    )
    print(summary)
    return summary


def main():
    """Process all configured sample pairs and write a run summary."""
    start_time = time.time()
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        results = list(executor.map(process_sample, SAMPLES))

    elapsed_time = round(time.time() - start_time, 2)
    log_path = os.path.join(REPORT_DIR, "paired_processing_log.txt")
    with open(log_path, "w") as log_handle:
        log_handle.write("Paired trimming started.\n")
        log_handle.writelines(f"{result}\n" for result in results)
        log_handle.write(
            f"Finished paired trimming. Total time: {elapsed_time} seconds\n"
        )
    print(f"Finished paired trimming. Total time: {elapsed_time} seconds")


if __name__ == "__main__":
    main()

"""
Job ID: 39555559
Compute host: rome003
Started: Tue Dec  8 16:22:39 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
RapidFuzz: 2.11.1
Completed CCA_TOPP2_SL1_r1: input_pairs=1158961, paired_trimmed=1147007, paired_unfound=11954, r1_unfound=1550, r2_unfound=10599, r2_three_prime_adaptor=4414, r2_three_prime_ecori_fallback=1026983, r2_three_prime_not_found=116965
Completed ACA_TOPP2_SL2_r3: input_pairs=706840, paired_trimmed=700684, paired_unfound=6156, r1_unfound=619, r2_unfound=5630, r2_three_prime_adaptor=54298, r2_three_prime_ecori_fallback=234948, r2_three_prime_not_found=411964
Completed CAA_BSA_r2: input_pairs=1075189, paired_trimmed=1065857, paired_unfound=9332, r1_unfound=2014, r2_unfound=8329, r2_three_prime_adaptor=21774, r2_three_prime_ecori_fallback=490003, r2_three_prime_not_found=555083
Completed AAA_TOPP2_SL2_r1: input_pairs=783544, paired_trimmed=777672, paired_unfound=5872, r1_unfound=517, r2_unfound=5444, r2_three_prime_adaptor=201106, r2_three_prime_ecori_fallback=170068, r2_three_prime_not_found=406926
Completed AAG_TOPP2_SL2_r2: input_pairs=988250, paired_trimmed=981447, paired_unfound=6803, r1_unfound=625, r2_unfound=6292, r2_three_prime_adaptor=138983, r2_three_prime_ecori_fallback=365872, r2_three_prime_not_found=477103
Completed CGA_TOPP2_SL1_r3: input_pairs=1450293, paired_trimmed=1440616, paired_unfound=9677, r1_unfound=1089, r2_unfound=8762, r2_three_prime_adaptor=6123, r2_three_prime_ecori_fallback=1362506, r2_three_prime_not_found=72902
Completed CAG_BSA_r3: input_pairs=2323175, paired_trimmed=2304775, paired_unfound=18400, r1_unfound=3308, r2_unfound=15374, r2_three_prime_adaptor=34347, r2_three_prime_ecori_fallback=1224870, r2_three_prime_not_found=1048584
Completed CGC_TOPP2_SL1_r2: input_pairs=1724004, paired_trimmed=1709819, paired_unfound=14185, r1_unfound=1673, r2_unfound=12781, r2_three_prime_adaptor=49624, r2_three_prime_ecori_fallback=1480206, r2_three_prime_not_found=181393
Completed CCG_BSA_r1: input_pairs=1101439, paired_trimmed=1090359, paired_unfound=11080, r1_unfound=2193, r2_unfound=9765, r2_three_prime_adaptor=29362, r2_three_prime_ecori_fallback=638383, r2_three_prime_not_found=423929
Finished paired trimming. Total time: 908.21 seconds
Completed: Tue Dec  8 16:37:49 EST 2026
"""
