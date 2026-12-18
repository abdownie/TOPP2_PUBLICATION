#!/usr/bin/env python3
"""Translate 3'UTR-processed concordant cDNAs from the viral coat-protein ATG.

Purpose and input
-----------------
Input:
    FASTA files named ``trimmed_3utr_concordant_*.fasta*`` from the preceding
    B_REMOVE_3UTR stage. Each record is expected to start with the known viral
    coat-protein translation-start sequence. These nucleotide sequences are
    reconstructed from the chosen reference transcript, not assembled directly
    from the reads. Transcript metadata may be carried in the description.

For each record, this program:
1. Verifies that the viral sequence, beginning with the coat-protein ATG, is
   at nucleotide position 1. Translation therefore starts in the viral frame,
   not at an Arabidopsis start codon.
2. Translates complete triplets with the standard genetic code. A stop codon
   is included as ``*`` and translation ends at the first in-frame stop.
   If there is no stop, translation continues through the last complete
   triplet; a leftover one or two nucleotides cannot encode an amino acid and
   are recorded in the CSV instead of being padded.
3. Writes one amino-acid FASTA record per input and a CSV audit row. The
   original FASTA description is retained; transcript and interval fields are
   copied to the report if present but are not independently validated.

The viral prefix is 20 nucleotides long, not a multiple of three. That length
is intentional for the construct: translation still begins at its first
``ATG``, and codons can cross the boundary from the viral sequence into the
Arabidopsis cDNA. Do not trim or pad that prefix here, since doing so would
change the fusion reading frame.

This stage translates sequences; it does not test whether a fusion is in the
native transcript's coding frame or biologically valid. In particular,
``viral_adaptor=ambiguous`` records are translated as supplied, not excluded or
resolved. A stop annotated by Stage B need not be in the viral translation
frame, so the first translated stop can differ or be absent.

Outputs and execution
---------------------
Python 3 and Biopython are required. Defaults are derived from the project
layout; ``--input-dir`` and ``--output-dir`` override them. Run
``python3 translate_hits.py --help`` for options. For a gzip input named
``trimmed_3utr_concordant_<sample>.fasta.gz``, the outputs are
``translated_trimmed_3utr_concordant_<sample>.faa.gz`` and
``translation_report_trimmed_3utr_concordant_<sample>.csv``. Plain FASTA is
also accepted, but filename suffix replacement assumes ``.fasta.gz``; output
proteins are gzip-compressed regardless of their resulting filename.

The report includes nucleotide length, protein length (including ``*`` when
present), the first in-frame stop and its 1-based amino-acid position, and
the final zero to two bases after the last complete input codon. Those trailing
bases are reported even when translation stopped earlier. They do not describe
all sequence downstream of an early stop. Existing outputs are replaced;
temporary files are promoted separately, not as an atomic FASTA/CSV pair.
"""

import argparse
import csv
import gzip
import os
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


PROJECT_ROOT = Path(__file__).resolve().parents[3]
# Stage B writes the processed nucleotide FASTA records here.
INPUT_DIR = PROJECT_ROOT / "STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS"
# Translated protein FASTAs and their audit reports are kept separate from
# the nucleotide input so the previous stage's data remain unchanged.
OUTPUT_DIR = Path(__file__).resolve().parent / "RESULTS"
# This exact 20-base prefix starts with ATG and is prepended by the
# concordance stage, including the complete viral-side EcoRI site.
VIRUS_TRANSLATION_START = "ATGCTCGGGGATCCGAATTC"


def open_text(path):
    """Open a FASTA file as text, transparently decompressing a .gz file."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def parse_description(record):
    """Read key=value metadata after the FASTA record ID, when present.

    For example, a header like
    ``>sample__read_1 transcript=AT1G01010.1 interval=1-450`` becomes a
    dictionary containing the transcript ID and mapped interval.
    """
    metadata = {}
    for field in record.description.split()[1:]:
        key, separator, value = field.partition("=")
        if separator:
            metadata[key] = value
    return metadata


def translate_record(record):
    """Translate one nucleotide record and return its protein and audit data.

    The sequence is not searched for an arbitrary ATG: the known viral prefix
    must be at the beginning, so its first base defines the translation frame.
    """
    sequence = str(record.seq).upper()
    if not sequence.startswith(VIRUS_TRANSLATION_START):
        raise ValueError(
            f"Record {record.id} does not begin with the expected viral "
            "coat-protein ATG sequence."
        )

    # A genetic code reads three nucleotides at a time. Discard only the
    # incomplete 1- or 2-base tail; padding it could invent an amino acid.
    complete_length = len(sequence) - (len(sequence) % 3)
    complete_sequence = sequence[:complete_length]

    # Translate in the viral frame, then retain the first stop as '*'. The
    # Stage B annotated stop may be in a different frame and is not consulted.
    protein = str(Seq(complete_sequence).translate(table=1, to_stop=False))
    stop_index = protein.find("*")
    stop_codon = ""
    stop_position = ""
    if stop_index >= 0:
        # Amino-acid index N corresponds to nucleotide positions 3N..3N+2.
        stop_codon = complete_sequence[stop_index * 3:stop_index * 3 + 3]
        # Report a human-friendly, one-based amino-acid position.
        stop_position = stop_index + 1
        # Downstream codons are not part of the output even if Stage B kept
        # them; the first in-frame stop itself remains visible as '*'.
        protein = protein[:stop_index + 1]

    # These are bases left over after the final complete codon. If a stop was
    # reached earlier, the report still records the physical sequence tail.
    trailing_bases = sequence[complete_length:]
    metadata = parse_description(record)
    return {
        "protein": protein,
        "stop_codon": stop_codon,
        "stop_position": stop_position,
        "trailing_bases": trailing_bases,
        "transcript_id": metadata.get("transcript", ""),
        "transcript_interval": metadata.get("interval", ""),
    }


def process_file(input_path, output_dir):
    """Translate one input FASTA and write its protein FASTA and CSV report."""
    # Replace the nucleotide FASTA suffix with .faa.gz for the protein output.
    protein_path = output_dir / (
        "translated_" + input_path.name.replace(".fasta.gz", ".faa.gz")
    )
    # The report keeps mapping and translation details linked by the record ID.
    report_path = output_dir / (
        "translation_report_" + input_path.name.replace(".fasta.gz", ".csv")
    )
    # Write temporary siblings first so a failed run does not leave a partial
    # protein FASTA looking like a complete result.
    temporary_path = protein_path.with_suffix(protein_path.suffix + ".tmp")
    temporary_report_path = report_path.with_suffix(report_path.suffix + ".tmp")

    try:
        with open_text(input_path) as input_handle, \
             gzip.open(temporary_path, "wt") as protein_handle, \
             temporary_report_path.open("w", newline="") as report_handle:
            report = csv.writer(report_handle)
            report.writerow(
                [
                    "Record_ID",
                    "Transcript_ID",
                    "Transcript_Interval",
                    "Nucleotide_Length",
                    "Translated_Amino_Acids",
                    "Stop_Codon",
                    "Stop_Amino_Acid_Position",
                    "Trailing_Untranslated_Bases",
                ]
            )
            # Stream records instead of collecting a whole sample in memory.
            for record in SeqIO.parse(input_handle, "fasta"):
                translation = translate_record(record)
                # Keep the original ID and description so translated proteins
                # can be traced back to the concordant transcript and interval.
                protein_record = SeqRecord(
                    Seq(translation["protein"]),
                    id=record.id,
                    name=record.name,
                    description=record.description,
                )
                SeqIO.write(protein_record, protein_handle, "fasta")
                # Protein length includes '*' if present. Trailing bases refer
                # to the entire input length, even after an earlier stop.
                report.writerow(
                    [
                        record.id,
                        translation["transcript_id"],
                        translation["transcript_interval"],
                        len(record.seq),
                        len(translation["protein"]),
                        translation["stop_codon"],
                        translation["stop_position"],
                        translation["trailing_bases"],
                    ]
                )

        # Promote both complete temporary files to their final names.
        os.replace(str(temporary_path), str(protein_path))
        os.replace(str(temporary_report_path), str(report_path))
    except Exception:
        # Keep the original error visible while removing partial temporary data.
        for path in (temporary_path, temporary_report_path):
            if path.exists():
                path.unlink()
        raise
    return protein_path, report_path


def main():
    """Parse command-line paths and process every matching stage-B FASTA."""
    parser = argparse.ArgumentParser(description=__doc__)
    # Defaults connect this stage directly to the repository's STEPTHREE
    # folders. These options allow small test datasets or alternate runs.
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()

    # Only B-stage output names are selected; this avoids translating the
    # earlier concordant FASTAs before their 3' UTR handling is complete.
    input_files = sorted(args.input_dir.glob("trimmed_3utr_concordant_*.fasta*"))
    if not input_files:
        raise FileNotFoundError(
            f"No 3'UTR-processed concordant FASTA files found in {args.input_dir}"
        )
    # Create the destination only after confirming there is work to do.
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for input_path in input_files:
        protein_path, report_path = process_file(input_path, args.output_dir)
        # Flush progress immediately in case this is run as a scheduled job.
        print(
            f"{input_path.name}: proteins={protein_path}; report={report_path}",
            flush=True,
        )


if __name__ == "__main__":
    main()

"""
Job ID: 39627578
Compute host: rome089
Started: Wed Dec 16 08:34:32 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 translation input FASTAs.
trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.csv
trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.csv
trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.csv
trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.csv
trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.csv
trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Wed Dec 16 08:34:39 EST 2026

Job ID: 39582979
Compute host: rome074
Started: Sat Dec 12 15:33:16 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 translation input FASTAs.
trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.csv
trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.csv
trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.csv
trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.csv
trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.csv
trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Sat Dec 12 15:33:24 EST 2026


Job ID: 39579423
Compute host: rome115
Started: Fri Dec 11 09:38:15 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 translation input FASTAs.
trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.csv
trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.csv
trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.csv
trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.csv
trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.csv
trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz: proteins=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translated_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.faa.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/C_TRANSLATE_HITS/RESULTS/translation_report_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Fri Dec 11 09:38:23 EST 2026
"""