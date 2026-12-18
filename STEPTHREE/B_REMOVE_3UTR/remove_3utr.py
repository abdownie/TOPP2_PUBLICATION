#!/usr/bin/env python3
"""Remove verified Arabidopsis 3' UTR sequence from concordant FASTA records.

Purpose
=======
This is the 3' UTR-removal stage for reference-reconstructed cDNA records
produced by the preceding concordant-pair workflow. Its goal is to retain the
viral leader and the transcript-derived portion through a candidate stop codon,
removing only the downstream 3' UTR when the input record spans that boundary.
On successful processing every input record is written to the output: records
that cannot be safely trimmed are preserved unchanged and the reason is
recorded in a CSV audit report.

Processing overview
===================
For each matching input FASTA, the program:

1. Loads the cDNA transcript FASTA and the 3' UTR FASTA into memory, keyed by
   FASTA record ID. Duplicate IDs and empty UTR records are errors. The two
   references must be from the same annotation release; the defaults in this
   script are the paired Araport11 files dated 20240409.
2. Finds a candidate boundary for each transcript. The reference 3' UTR must
   match the exact suffix of that transcript, and the three bases immediately
   before the suffix must be a canonical DNA stop codon (``TAA``, ``TAG``, or
   ``TGA``). This verifies a triplet next to the annotated UTR, not an
   annotated coding frame or its relationship to the viral fusion frame.
   UTR sequences are assumed to already be in transcript orientation; this
   program does not reverse-complement or approximately align them.
3. Checks every concordant record against its transcript ID, annotated
   interval, and ``viral_adaptor`` status. The sequence must contain the
   20-nt viral leader, plus ``AAGC`` only when the status is ``present``; the
   remaining sequence must exactly match the interval in the cDNA reference.
   A mismatch raises an error rather than risking a trim based on incorrect
   coordinates.
4. Trims only if the read crosses the candidate UTR boundary and contains the
   complete stop codon. The viral leader and stop codon are retained. If the
   stop is absent, incomplete, or cannot be verified, the sequence is kept
   unchanged and the report gives the reason.

Coordinates
===========
Input ``interval=START-END`` metadata is **1-based, inclusive**. Internally,
the program converts it to a 0-based, half-open interval ``[start, end)``:
the start is decremented by one, while the end is already the correct Python
slice end. ``First_3UTR_Position`` and ``Coding_End_Position`` in the report
are 1-based positions. The stop-codon interval is also reported as a
1-based inclusive range.

Expected input and references
=============================
Input files are read from the input directory's top level and must match
``concordant_*.fasta*``. Plain-text FASTA and gzip-compressed FASTA are
supported. Each record description must include a transcript ID, interval, and explicit
adaptor status, for example::

    read_001 transcript=AT1G00010.1 interval=25-180 viral_adaptor=present

The status must be ``present``, ``absent``, or ``ambiguous``. Ambiguous
records are processed using the 20-nt viral prefix without an added adaptor;
their UTR can still be trimmed and their ambiguous status is retained.
The later translation stage translates them without resolving their frame;
the nucleotide-consensus stage rejects ambiguous junctions. The
transcript ID must match a record ID in the cDNA reference. Missing or
malformed metadata, an unknown transcript, a missing viral prefix, or a
sequence/coordinate mismatch is treated as an input error.

By default, paths are derived from this script's location and the expected
project directory layout. The command-line options can instead point to
alternate input, output, or reference files. Run
``python3 remove_3utr.py --help`` to see the options. For example, to use
alternate paths::

    python3 remove_3utr.py \\
        --input-dir /data/concordant \\
        --output-dir /data/trimmed \\
        --transcriptome /data/reference/cdna.fasta.gz \\
        --utr-fasta /data/reference/three_prime_utr.fasta.gz

Python 3 and Biopython are required. The standard-library modules used for
argument parsing, gzip files, CSV reports, and paths are included with Python.

Outputs and interpretation
==========================
For each input, the program writes a gzip-compressed FASTA prefixed with
``trimmed_3utr_`` and a CSV report prefixed with ``utr_report_``. For example,
``concordant_sample.fasta.gz`` produces
``trimmed_3utr_concordant_sample.fasta.gz`` and
``utr_report_concordant_sample.csv``. The output FASTA keeps all records and
updates each record's ``interval`` metadata to match its output sequence. If
the complete stop codon is present, ``coding_end`` and ``stop_codon`` are
added to the description.

The output FASTA is gzip-compressed even when a plain-text FASTA is supplied
as input. The output filename is based on the input filename; use ``.fasta.gz``
inputs if you want the output suffix to explicitly indicate compression.
The report suffix replacement likewise assumes ``.fasta.gz``; a plain
``.fasta`` input yields a report name ending in ``.fasta`` rather than ``.csv``.

The CSV has one row per input record:

* ``Record_ID`` and ``Transcript_ID`` identify the FASTA record and reference.
* ``Input_Interval`` is the original transcript interval.
* ``First_3UTR_Position`` is the first UTR base; ``Coding_End_Position`` is
  the last base of the stop codon.
* ``Stop_Codon`` and ``Stop_Codon_Interval`` describe the reference stop when
  a boundary was verified. ``Stop_Codon_Present`` is ``yes``, ``no``, or
  ``unknown`` (unknown means no boundary could be established).
* ``Status`` is ``trimmed`` or ``unchanged``. ``Reason`` is empty for a
  successful trim and otherwise identifies why the sequence was retained.

The current ``Reason`` values are:

* ``no_3UTR_fasta_record``: the UTR reference has no record for the transcript.
* ``3UTR_sequence_not_transcript_suffix``: the annotated UTR is not an exact
  suffix of the matching cDNA record.
* ``stop_codon_not_verified_in_transcript``: the three transcript bases before
  the annotated UTR are not a canonical stop codon.
* ``3UTR_not_present_in_read``: the read ends at or before the UTR boundary.
* ``3UTR_present_but_stop_codon_not_in_read``: the read starts in the UTR, so
  it does not contain the stop codon.
* ``complete_stop_codon_not_in_read``: the read crosses the boundary but has
  fewer than three transcript bases before it.
* ``stop_codon_not_verified_in_read``: the read sequence does not contain the
  expected stop codon at the annotated position.

The script does not protect existing output files from being overwritten.
The FASTA is first written to a temporary file and replaced after successful
processing; the CSV is written directly and may be partial after an error.
Choose an output directory accordingly.
"""

import argparse
import csv
import gzip
import os
from collections import namedtuple
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# The defaults below assume this script remains in the project layout used by
# the concordant-pair workflow. CLI arguments let users run it elsewhere.
PROJECT_ROOT = Path(__file__).resolve().parents[3]
# Stage A's reconstructed FASTAs contain the viral prefix, the transcript
# segment, and transcript ID/interval metadata in each record description.
INPUT_DIR = (
    PROJECT_ROOT
    / "STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS"
)
OUTPUT_DIR = Path(__file__).resolve().parent / "RESULTS"
# The UTR sequences and cDNA transcripts must use the same Araport11 release.
TRANSCRIPTOME_DIR = PROJECT_ROOT / "STEPTHREE/Arabidopsis_transcriptome"
TRANSCRIPTOME_PATH = (
    TRANSCRIPTOME_DIR
    / "Araport11_cdna_20240409.gz"
)
UTR_FASTA_PATH = TRANSCRIPTOME_DIR / "Araport11_3_utr_20240409.gz"
VIRUS_TRANSLATION_START = "ATGCTCGGGGATCCGAATTC"
# Nuclear stop codons, written as DNA rather than RNA triplets.
STOP_CODONS = frozenset(("TAA", "TAG", "TGA"))
# Each transcript gets either a safe stop boundary or an explanatory reason
# why no safe boundary could be established.
TranscriptBoundary = namedtuple("TranscriptBoundary", "offset reason")


def open_text(path):
    """Open a FASTA path as text, selecting gzip based on its final suffix."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_transcriptome(path):
    """Load uppercase transcript sequences, keyed by unique FASTA record ID.

    FASTA IDs are the lookup key used by concordant-record metadata. Duplicate
    IDs are rejected because choosing one duplicate could validate a read
    against the wrong transcript sequence.
    """
    transcripts = {}
    with open_text(path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in transcripts:
                raise ValueError(f"Duplicate transcript ID in {path}: {record.id}")
            transcripts[record.id] = str(record.seq).upper()
    if not transcripts:
        raise ValueError(f"No transcript FASTA records found in {path}")
    return transcripts


def find_stop_boundaries(utr_fasta_path, transcripts):
    """Find verified stop-codon boundaries from transcript-oriented 3' UTRs.

    The returned offset is 0-based and is also the first index of the UTR in
    the transcript (the exclusive end of the coding sequence). ``None`` means
    that this transcript has no boundary safe enough to use; the reason is
    retained so the per-record report can explain why trimming was skipped.
    """
    utr_sequences = {}
    with open_text(utr_fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in utr_sequences:
                raise ValueError(
                    f"Duplicate 3' UTR transcript ID in {utr_fasta_path}: {record.id}"
                )
            sequence = str(record.seq).upper()
            if not sequence:
                raise ValueError(
                    f"Empty 3' UTR sequence in {utr_fasta_path}: {record.id}"
                )
            utr_sequences[record.id] = sequence
    if not utr_sequences:
        raise ValueError(f"No 3' UTR FASTA records found in {utr_fasta_path}")

    boundaries = {}
    for transcript_id, transcript in transcripts.items():
        # Match by transcript ID, then require an exact transcript-oriented
        # suffix. This avoids inferring a boundary from a partial/ambiguous hit.
        utr = utr_sequences.get(transcript_id)
        if utr is None:
            boundaries[transcript_id] = TranscriptBoundary(
                None, "no_3UTR_fasta_record"
            )
        elif not transcript.endswith(utr):
            boundaries[transcript_id] = TranscriptBoundary(
                None, "3UTR_sequence_not_transcript_suffix"
            )
        else:
            # The UTR starts at this offset. The adjacent triplet immediately
            # before it must be a canonical stop in the transcript sequence.
            boundary = len(transcript) - len(utr)
            if (
                boundary < 3
                or transcript[boundary - 3:boundary] not in STOP_CODONS
            ):
                boundaries[transcript_id] = TranscriptBoundary(
                    None, "stop_codon_not_verified_in_transcript"
                )
            else:
                boundaries[transcript_id] = TranscriptBoundary(boundary, "")
    return boundaries


def parse_concordant_metadata(record):
    """Extract transcript coordinates and adaptor status written by stage A.

    The expected description contains whitespace-separated ``key=value``
    fields, including ``transcript=ID`` and ``interval=START-END``.
    The header interval is 1-based inclusive. This function converts only the
    start to 0-based; the inclusive end is already the correct exclusive end
    for a Python slice.
    """
    fields = {}
    for item in record.description.split()[1:]:
        key, separator, value = item.partition("=")
        if separator:
            fields[key] = value
    transcript_id = fields.get("transcript")
    interval = fields.get("interval", "")
    adaptor_status = fields.get("viral_adaptor")
    if not transcript_id:
        raise ValueError(f"Missing transcript= metadata in FASTA record {record.id}")
    if adaptor_status not in ("present", "absent", "ambiguous"):
        raise ValueError(
            f"Missing or invalid viral_adaptor metadata in FASTA record {record.id}"
        )
    try:
        start, end = [int(value) for value in interval.split("-", 1)]
    except (TypeError, ValueError):
        raise ValueError(f"Invalid transcript interval in FASTA record {record.id}")
    if start < 1 or end < start:
        raise ValueError(f"Invalid transcript interval in FASTA record {record.id}")
    return transcript_id, start - 1, end, adaptor_status


def trim_record(record, transcripts, boundaries):
    """Trim a record at its verified stop/UTR boundary when possible.

    Return (sequence, status, boundary_offset, reason). Reads that do not reach
    the UTR, lack a complete stop codon, or cannot verify the stop are returned
    unchanged. This preserves partial coding reads for the next translation
    stage, as well as preventing an incomplete stop codon from being mistaken
    for a valid coding end.

    Decisions are evaluated in transcript coordinates, not by searching the
    read for a short UTR motif. The interval/reference checks below establish
    that the record's sequence and coordinates agree before any slicing occurs.
    """
    sequence = str(record.seq).upper()
    # Stage A prepends this viral segment. Depending on the metadata, AAGC may
    # follow it before the reference-derived transcript sequence begins.
    if not sequence.startswith(VIRUS_TRANSLATION_START):
        raise ValueError(
            f"Viral translation-start sequence is missing from FASTA record {record.id}"
        )
    transcript_id, start, end, adaptor_status = parse_concordant_metadata(record)
    transcript = transcripts.get(transcript_id)
    if transcript is None:
        raise ValueError(
            f"Transcript {transcript_id} from FASTA record {record.id} "
            "is absent from the Araport11 transcriptome"
        )
    # Ambiguous junctions use the same physical prefix as absent junctions;
    # their distinct metadata remains available to downstream analyses.
    leader = VIRUS_TRANSLATION_START
    if adaptor_status == "present":
        leader += "AAGC"
    if not sequence.startswith(leader):
        raise ValueError(
            f"Viral leader does not match adaptor metadata for {record.id}"
        )
    transcript_segment = sequence[len(leader):]
    # The interval metadata must describe precisely the appended transcript
    # segment. A mismatch means coordinates cannot safely guide trimming.
    if end > len(transcript) or len(transcript_segment) != end - start:
        raise ValueError(
            f"Sequence length does not match transcript interval for {record.id}"
        )
    if transcript_segment != transcript[start:end]:
        raise ValueError(
            f"Sequence does not match annotated transcript interval for {record.id}"
        )

    boundary_info = boundaries[transcript_id]
    if boundary_info.offset is None:
        # Without a matching UTR and a verified reference stop, there is no
        # trustworthy position at which to cut this transcript.
        return sequence, "unchanged", None, boundary_info.reason
    boundary = boundary_info.offset
    if end <= boundary:
        # This interval ends before or exactly at the first UTR base; no UTR
        # bases need to be removed.
        return sequence, "unchanged", boundary, "3UTR_not_present_in_read"
    if start >= boundary:
        # This interval begins in the UTR, so the stop is outside the read.
        # Keep the read rather than fabricate a stop codon that was not read.
        return (
            sequence,
            "unchanged",
            boundary,
            "3UTR_present_but_stop_codon_not_in_read",
        )

    # Number of transcript bases from this reconstructed interval's start
    # through the reference stop. The stop's position alone does not establish
    # that it is in frame with the viral translation start.
    retained_length = boundary - start
    if retained_length < 3:
        # The record contains less than a full triplet before the UTR boundary.
        return sequence, "unchanged", boundary, "complete_stop_codon_not_in_read"
    if transcript_segment[retained_length - 3:retained_length] not in STOP_CODONS:
        # A coordinate boundary alone is not enough; verify the stop in the
        # actual read segment before removing any downstream sequence.
        return sequence, "unchanged", boundary, "stop_codon_not_verified_in_read"

    # Keep the viral leader and all transcript bases up to and including the
    # stop codon; discard only the transcript's downstream 3' UTR.
    trimmed = leader + transcript_segment[:retained_length]
    return trimmed, "trimmed", boundary, ""


def updated_description(
    record, sequence, transcript_start, leader_length, stop_codon, coding_end
):
    """Refresh interval metadata and optionally flag the retained stop codon.

    After trimming, the old A-stage interval could overstate the transcript
    sequence length. This recalculates the interval for trimmed and unchanged
    records alike, preserves unrelated header fields, and adds ``coding_end``
    and ``stop_codon`` only when the complete stop is present in the read.
    """
    # Removing the viral prefix leaves the number of transcript bases in the
    # output. Add that length to the original 0-based transcript start.
    transcript_end = transcript_start + len(sequence) - leader_length
    fields = []
    interval_written = False
    for field in record.description.split():
        if field.startswith("interval="):
            # Replace stale A-stage coordinates with coordinates of this output.
            fields.append(
                f"interval={transcript_start + 1}-{transcript_end}"
            )
            interval_written = True
        elif field.startswith(("coding_end=", "stop_codon=")):
            # Avoid duplicate metadata if this file is processed again.
            continue
        else:
            fields.append(field)
    if not interval_written:
        fields.append(f"interval={transcript_start + 1}-{transcript_end}")
    if stop_codon:
        # coding_end is 1-based inclusive; it is the final base of the stop
        # codon (and one base before the first 3'UTR position).
        fields.extend(
            [f"coding_end={coding_end}", f"stop_codon={stop_codon}"]
        )
    return " ".join(fields)


def process_file(input_path, output_dir, transcripts, boundaries):
    """Process one FASTA and create its compressed output and per-record audit.

    The CSV is opened alongside the output FASTA so each record's trimming
    decision and coordinates are recorded as it is handled. The FASTA is
    written to a temporary path and moved into place only after processing
    completes, preventing a failed run from leaving a partial FASTA under its
    final name.
    """
    # Prefix output names to distinguish this stage from its input; all input
    # records remain present, including records that were not trimmed.
    output_path = output_dir / ("trimmed_3utr_" + input_path.name)
    report_path = output_dir / (
        "utr_report_" + input_path.name.replace(".fasta.gz", ".csv")
    )
    temporary_path = output_path.with_suffix(output_path.suffix + ".tmp")
    counts = {"trimmed": 0, "unchanged": 0}

    try:
        with open_text(input_path) as input_handle, \
             gzip.open(temporary_path, "wt") as output_handle, \
             report_path.open("w", newline="") as report_handle:
            report = csv.writer(report_handle)
            # A single row per input record records both the decision and the
            # annotation coordinates used to make it.
            report.writerow(
                [
                    "Record_ID",
                    "Transcript_ID",
                    "Input_Interval",
                    "First_3UTR_Position",
                    "Coding_End_Position",
                    "Stop_Codon",
                    "Stop_Codon_Interval",
                    "Stop_Codon_Present",
                    "Status",
                    "Reason",
                ]
            )
            for record in SeqIO.parse(input_handle, "fasta"):
                # Parse coordinates here for the audit row. trim_record also
                # parses them because it is the public per-record decision
                # function and must validate its own inputs.
                transcript_id, start, end, adaptor_status = parse_concordant_metadata(record)
                sequence, status, boundary, reason = trim_record(
                    record, transcripts, boundaries
                )
                counts[status] += 1
                stop_codon = ""
                stop_interval = ""
                stop_present = "unknown"
                if boundary is not None:
                    # The verified reference triplet before the boundary is
                    # the annotated stop codon, even if this read does not
                    # cover it; Stop_Codon_Present records that distinction.
                    stop_codon = transcripts[transcript_id][boundary - 3:boundary]
                    stop_interval = f"{boundary - 2}-{boundary}"
                    # The verified reference stop can be reported even when
                    # the reconstructed interval does not contain it.
                    # start/end are 0-based half-open; the stop is present only
                    # if the interval spans all three transcript coordinates.
                    stop_present = (
                        "yes"
                        if start <= boundary - 3 and end >= boundary
                        else "no"
                    )
                if sequence is not None:
                    output_record = SeqRecord(
                        Seq(sequence),
                        id=record.id,
                        name=record.name,
                        description=updated_description(
                            record,
                            sequence,
                            start,
                            len(VIRUS_TRANSLATION_START)
                            + (4 if adaptor_status == "present" else 0),
                            stop_codon if stop_present == "yes" else "",
                            boundary,
                        ),
                    )
                    SeqIO.write(output_record, output_handle, "fasta")
                # First_3UTR_Position is one-based; Coding_End_Position is the
                # stop codon's final one-based coordinate.
                report.writerow(
                    [
                        record.id,
                        transcript_id,
                        f"{start + 1}-{end}",
                        "" if boundary is None else boundary + 1,
                        "" if boundary is None else boundary,
                        stop_codon,
                        stop_interval,
                        stop_present,
                        status,
                        reason,
                    ]
                )

        os.replace(str(temporary_path), str(output_path))
    except Exception:
        # Remove an incomplete FASTA, but allow the original exception to
        # propagate so a failed sample cannot look like a successful run.
        if temporary_path.exists():
            temporary_path.unlink()
        raise
    return counts, output_path, report_path


def main():
    """Validate paths and references, then process every matching input FASTA."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    # Options support local test references and alternate input/output folders.
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--transcriptome", type=Path, default=TRANSCRIPTOME_PATH)
    parser.add_argument("--utr-fasta", type=Path, default=UTR_FASTA_PATH)
    args = parser.parse_args()

    # Deliberately limit discovery to the expected Stage A filename pattern;
    # sorting makes processing and logs deterministic across filesystems.
    input_files = sorted(args.input_dir.glob("concordant_*.fasta*"))
    if not input_files:
        raise FileNotFoundError(
            f"No concordant FASTA files found in {args.input_dir}"
        )

    if not args.transcriptome.is_file():
        raise FileNotFoundError(f"Transcript FASTA not found: {args.transcriptome}")
    if not args.utr_fasta.is_file():
        raise FileNotFoundError(f"3' UTR FASTA not found: {args.utr_fasta}")

    # Load references once, not once per sample. This both avoids repeated
    # I/O and ensures every sample uses the same transcript/UTR definitions.
    transcripts = read_transcriptome(args.transcriptome)
    boundaries = find_stop_boundaries(args.utr_fasta, transcripts)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for input_path in input_files:
        # Each sample gets an independent output FASTA and decision report.
        counts, output_path, report_path = process_file(
            input_path, args.output_dir, transcripts, boundaries
        )
        print(
            f"{input_path.name}: retained "
            f"{counts['trimmed'] + counts['unchanged']:,} records "
            f"({counts['trimmed']:,} trimmed, {counts['unchanged']:,} unchanged); "
            f"FASTA={output_path}; report={report_path}",
            flush=True,
        )


if __name__ == "__main__":
    main()

"""
Job ID: 39627565
Compute host: rome089
Started: Wed Dec 16 08:32:47 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 concordant FASTA files.
concordant_AAA_TOPP2_SL2_r1.fasta.gz: retained 10,881 records (4,567 trimmed, 6,314 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAA_TOPP2_SL2_r1.csv
concordant_AAG_TOPP2_SL2_r2.fasta.gz: retained 15,562 records (4,855 trimmed, 10,707 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAG_TOPP2_SL2_r2.csv
concordant_ACA_TOPP2_SL2_r3.fasta.gz: retained 13,098 records (4,134 trimmed, 8,964 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_ACA_TOPP2_SL2_r3.csv
concordant_CCA_TOPP2_SL1_r1.fasta.gz: retained 7,423 records (2,255 trimmed, 5,168 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CCA_TOPP2_SL1_r1.csv
concordant_CGA_TOPP2_SL1_r3.fasta.gz: retained 1,109 records (478 trimmed, 631 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGA_TOPP2_SL1_r3.csv
concordant_CGC_TOPP2_SL1_r2.fasta.gz: retained 11,739 records (3,478 trimmed, 8,261 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Wed Dec 16 08:32:58 EST 2026


Job ID: 39582949
Compute host: rome087
Started: Sat Dec 12 15:30:36 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 concordant FASTA files.
concordant_AAA_TOPP2_SL2_r1.fasta.gz: retained 13,474 records (6,608 trimmed, 6,866 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAA_TOPP2_SL2_r1.csv
concordant_AAG_TOPP2_SL2_r2.fasta.gz: retained 16,638 records (5,129 trimmed, 11,509 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAG_TOPP2_SL2_r2.csv
concordant_ACA_TOPP2_SL2_r3.fasta.gz: retained 14,206 records (4,073 trimmed, 10,133 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_ACA_TOPP2_SL2_r3.csv
concordant_CCA_TOPP2_SL1_r1.fasta.gz: retained 7,483 records (2,263 trimmed, 5,220 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CCA_TOPP2_SL1_r1.csv
concordant_CGA_TOPP2_SL1_r3.fasta.gz: retained 1,131 records (484 trimmed, 647 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGA_TOPP2_SL1_r3.csv
concordant_CGC_TOPP2_SL1_r2.fasta.gz: retained 11,838 records (3,502 trimmed, 8,336 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Sat Dec 12 15:30:47 EST 2026


Job ID: 39579396
Compute host: rome087
Started: Fri Dec 11 09:31:22 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 concordant FASTA files.
concordant_AAA_TOPP2_SL2_r1.fasta.gz: retained 13,390 records (6,597 trimmed, 6,793 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAA_TOPP2_SL2_r1.csv
concordant_AAG_TOPP2_SL2_r2.fasta.gz: retained 16,598 records (5,008 trimmed, 11,590 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAG_TOPP2_SL2_r2.csv
concordant_ACA_TOPP2_SL2_r3.fasta.gz: retained 14,191 records (3,944 trimmed, 10,247 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_ACA_TOPP2_SL2_r3.csv
concordant_CCA_TOPP2_SL1_r1.fasta.gz: retained 7,480 records (2,263 trimmed, 5,217 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CCA_TOPP2_SL1_r1.csv
concordant_CGA_TOPP2_SL1_r3.fasta.gz: retained 1,130 records (484 trimmed, 646 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGA_TOPP2_SL1_r3.csv
concordant_CGC_TOPP2_SL1_r2.fasta.gz: retained 11,831 records (3,502 trimmed, 8,329 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Fri Dec 11 09:31:33 EST 2026

Job ID: 39559952
Compute host: rome105
Started: Wed Dec  9 13:40:40 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Validated 6 concordant FASTA files.
concordant_AAA_TOPP2_SL2_r1.fasta.gz: retained 13,307 records (6,597 trimmed, 6,710 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAA_TOPP2_SL2_r1.csv
concordant_AAG_TOPP2_SL2_r2.fasta.gz: retained 16,583 records (5,007 trimmed, 11,576 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_AAG_TOPP2_SL2_r2.csv
concordant_ACA_TOPP2_SL2_r3.fasta.gz: retained 14,156 records (3,944 trimmed, 10,212 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_ACA_TOPP2_SL2_r3.csv
concordant_CCA_TOPP2_SL1_r1.fasta.gz: retained 7,479 records (2,263 trimmed, 5,216 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CCA_TOPP2_SL1_r1.csv
concordant_CGA_TOPP2_SL1_r3.fasta.gz: retained 1,130 records (484 trimmed, 646 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGA_TOPP2_SL1_r3.csv
concordant_CGC_TOPP2_SL1_r2.fasta.gz: retained 11,831 records (3,502 trimmed, 8,329 unchanged); FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS/utr_report_concordant_CGC_TOPP2_SL1_r2.csv
Completed: Wed Dec  9 13:40:51 EST 2026

"""