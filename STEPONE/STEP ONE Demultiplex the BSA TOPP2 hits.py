#!/usr/bin/env python3
# This script must be run with Python 3. It reads local files; it does not download data.
# Author: Pontius.

# gzip reads and writes FASTQ files compressed with gzip (.gz).
import gzip
# os.path.join builds paths using the current operating system's path separator.
import os
# shutil removes the temporary output directory after a run.
import shutil
# tempfile creates a private staging directory so invalid input cannot replace
# results from an earlier successful run.
import tempfile
# openpyxl writes a small retained-read audit workbook for each sample.
from openpyxl import Workbook
# rapidfuzz is an external Python dependency used for approximate motif comparison.
from rapidfuzz.distance import Levenshtein

"""
Demultiplex paired-end Illumina reads using a three-base barcode in R1 and a
near-exact sequence motif at a fixed position in R1. Both mates of each accepted
pair are written to the same sample output. Pairs that fail the checks go to
the unassigned outputs. Assignment counts and percentages are printed at the end.

Important when moving this script to another computer:
- The two named input files must already be in the "RAW DATA" directory beside
  this script. The script does not locate or download the FASTQs.
- The output directory is created automatically if possible. Output files are
  written to a temporary directory and replace files with the same names only
  after both inputs have been processed and validated successfully.
- The compressed inputs are decompressed as they are read; no full-size
  uncompressed copies are created. The demultiplexed output files are also gzip
  compressed.

Program flow and data contract:
1. Resolve the input and output paths from this script's location, then check
   that both input files exist.
2. Read and validate one four-line record from each compressed FASTQ. Check
   sequence/quality lengths, normalize common `/1`/`/2` and Illumina mate
   markers, and require the R1 and R2 identifiers to match.
3. Use only the R1 sequence to choose an output: extract its three-base barcode
   from sequence positions 3-5, then compare the following fixed-length window
   with `motif`. A known barcode and a distance no greater than
   `motif_max_mismatch` are both required for sample assignment.
4. Write the original R1 and R2 records together to temporary sample files,
   or together to temporary unassigned files if an assignment check fails.
   Record the first 50 retained R1 reads for each sample in a separate
   temporary Excel workbook; unassigned reads are not included.
   R2 is passed through unchanged; its sequence is not examined.
5. After both inputs end together and all records pass validation, replace the
   final output files with the completed temporary files, then report counts
   and percentages of input pairs processed for each barcode and unassigned.

The script expects ordinary four-line FASTQ records, matching record order and
counts in the two mates, and sequence layout with the barcode at positions 3-5
and the motif starting immediately after the assumed five-base prefix. It
checks record structure, sequence/quality lengths, paired identifiers, and
that both files end together. It does not verify the first two prefix bases
("TC"); that remains an assumption of the input format.
"""

# --- Settings and Barcode/Motif definitions ---

# Map each expected three-base barcode to the sample prefix used for output names.
# These exact barcode strings are matched; barcode errors are not tolerated.
barcode_map = {
    "AAA": "AAA_TOPP2_SL2_r1",
    "AAG": "AAG_TOPP2_SL2_r2",
    "ACA": "ACA_TOPP2_SL2_r3",
    "CCA": "CCA_TOPP2_SL1_r1",
    "CGC": "CGC_TOPP2_SL1_r2",
    "CGA": "CGA_TOPP2_SL1_r3",
    "CCG": "CCG_BSA_r1",
    "CAA": "CAA_BSA_r2",
    "CAG": "CAG_BSA_r3"
}
# Motif expected in R1, immediately after the assumed five-base prefix ("TC"
# followed by the barcode). The code checks the motif position, but does not
# independently verify that the first two bases are actually "TC".
motif = "GGAGCTGTCGTATTCCAGTCAGG"
# Maximum Levenshtein edit distance accepted between the fixed-length read
# substring and motif. Since the substring is cut to motif length, this is not
# a sliding search and does not shift the motif window to accommodate an indel.
motif_max_mismatch = 3
retained_preview_limit = 50

# Resolve paths relative to this script so it can be run from any working
# directory. Keep both raw FASTQs in STEPONE/RAW DATA.
script_dir = os.path.dirname(os.path.abspath(__file__))
indir = os.path.join(script_dir, "RAW DATA")
# A clearly named folder beside this script will contain all demultiplexed data.
outdir = os.path.join(script_dir, "TOPP2_BSA_demultiplexed")
# Paired input names: R1 supplies the barcode/motif decision; R2 is passed
# through unchanged for the matching pair. gzip.open decompresses each input
# while reading; do not unzip the files manually.
r1_filename = "ABD03152017_S1_L001_R1_001.fastq.gz"
r2_filename = "ABD03152017_S1_L001_R2_001.fastq.gz"

# Confirm both inputs are present before creating/truncating any outputs. This
# gives a clear error if a filename or location is wrong and protects prior
# results from an avoidable empty-output run.
r1_path = os.path.join(indir, r1_filename)
r2_path = os.path.join(indir, r2_filename)
for input_path in (r1_path, r2_path):
    if not os.path.isfile(input_path):
        raise FileNotFoundError(
            f"Required input FASTQ not found: {input_path}\n"
            "Place both .fastq.gz files in the RAW DATA folder beside this script."
        )

# Create the output folder (and any missing parents) only after confirming
# that both input files exist. A private staging directory below holds this
# run's outputs until input validation and processing have both succeeded.
os.makedirs(outdir, exist_ok=True)
staging_dir = tempfile.mkdtemp(prefix=".demultiplexing-", dir=outdir)

# --- Prepare output file handles and counters for each barcode and for unassigned reads ---

# `output_handles` maps a barcode (or "UNASSIGNED") to its paired R1/R2 writers.
# `read_counts` counts pairs, not individual mates.
output_handles = {}
output_filenames = {}
read_counts = {}
preview_workbooks = {}
preview_counts = {}
preview_headers = (
    "Entry #",
    "FASTQ header",
    "Sequence",
    "Separator",
    "Quality",
    "Bases 1-5",
    "Barcode (bases 3-5)",
    "Mapped sample",
    "Motif window (bases 6-28)",
    "Levenshtein distance",
    "Script result",
    "Decision reason",
)

def read_fastq_record(fastq_file, input_path, record_number):
    """Read and validate one four-line FASTQ record, or return None at clean EOF."""
    header = fastq_file.readline()
    if header == "":
        return None

    lines = [header] + [fastq_file.readline() for _ in range(3)]
    if any(line == "" for line in lines):
        raise ValueError(
            f"Incomplete FASTQ record {record_number} in {input_path}: "
            "expected four lines."
        )

    header_text = lines[0].rstrip("\r\n")
    sequence = lines[1].rstrip("\r\n")
    separator = lines[2].rstrip("\r\n")
    quality = lines[3].rstrip("\r\n")

    if not header_text.startswith("@") or not header_text[1:].split():
        raise ValueError(
            f"Invalid FASTQ identifier at record {record_number} in {input_path}."
        )
    if not sequence:
        raise ValueError(
            f"Empty sequence at record {record_number} in {input_path}."
        )
    if not separator.startswith("+"):
        raise ValueError(
            f"Invalid FASTQ separator at record {record_number} in {input_path}: "
            "expected a line beginning with '+'."
        )
    if len(sequence) != len(quality):
        raise ValueError(
            f"Sequence/quality length mismatch at record {record_number} in "
            f"{input_path}: {len(sequence)} bases and {len(quality)} quality "
            "characters."
        )

    return lines


def normalized_read_id(header, expected_mate, input_path, record_number):
    """Return the read ID without a standard mate marker and validate that marker."""
    fields = header.rstrip("\r\n")[1:].split()
    read_id = fields[0]

    # Older FASTQ headers commonly end in /1 or /2; CASAVA headers instead
    # place the mate number at the start of the second whitespace-delimited field.
    if read_id.endswith("/1") or read_id.endswith("/2"):
        mate_number = read_id[-1]
        if mate_number != expected_mate:
            raise ValueError(
                f"Unexpected mate marker /{mate_number} at record "
                f"{record_number} in {input_path}; expected /{expected_mate}."
            )
        read_id = read_id[:-2]

    if len(fields) > 1:
        casava_mate = fields[1].split(":", 1)[0]
        if casava_mate in ("1", "2") and casava_mate != expected_mate:
            raise ValueError(
                f"Unexpected CASAVA mate marker {casava_mate} at record "
                f"{record_number} in {input_path}; expected {expected_mate}."
            )

    return read_id


def close_outputs():
    """Close every output so buffered text is flushed and gzip streams are finalized."""
    for paired_outputs in output_handles.values():
        for output in paired_outputs:
            if output is not None and not output.closed:
                output.close()

# --- Main Processing Loop ---

total_reads = 0  # Counts pairs processed (one R1 record plus one R2 record).

try:
    # Files are opened inside the protected block so a setup or processing
    # failure still closes any writers and removes this run's staging files.
    for code, name in barcode_map.items():
        # Stage each barcode's paired gzip outputs; do not touch prior results yet.
        r1_name = f"{name}_R1.fastq.gz"
        r2_name = f"{name}_R2.fastq.gz"
        preview_name = f"first_50_retained_{name}_R1.xlsx"
        # Register each handle as soon as it opens so cleanup can close R1 even
        # if opening its corresponding R2 output fails.
        output_handles[code] = [None, None]
        output_handles[code][0] = gzip.open(os.path.join(staging_dir, r1_name), "wt")
        output_handles[code][1] = gzip.open(os.path.join(staging_dir, r2_name), "wt")
        output_filenames[code] = (r1_name, r2_name, preview_name)
        read_counts[code] = 0
        preview_counts[code] = 0
        preview_workbooks[code] = Workbook(write_only=True)
        preview_sheet = preview_workbooks[code].create_sheet(
            title="First 50 retained R1"
        )
        preview_sheet.append(preview_headers)

    # These staged files collect pairs that fail the barcode/motif assignment checks.
    unassigned_names = ("unassigned_R1.fastq.gz", "unassigned_R2.fastq.gz")
    output_handles["UNASSIGNED"] = [None, None]
    output_handles["UNASSIGNED"][0] = gzip.open(
        os.path.join(staging_dir, unassigned_names[0]), "wt"
    )
    output_handles["UNASSIGNED"][1] = gzip.open(
        os.path.join(staging_dir, unassigned_names[1]), "wt"
    )
    output_filenames["UNASSIGNED"] = unassigned_names
    read_counts["UNASSIGNED"] = 0

    # Open both inputs as decoded text. A FASTQ record conventionally has four
    # lines: identifier, sequence, separator, and quality. Failure to open or
    # decompress either input raises an exception; it is not silently ignored.
    with gzip.open(r1_path, "rt") as r1_file, \
         gzip.open(r2_path, "rt") as r2_file:

        # Read and validate one record from each mate. Both must reach EOF on the
        # same iteration, and their normalized identifiers must match.
        while True:
            next_record = total_reads + 1
            r1_lines = read_fastq_record(r1_file, r1_path, next_record)
            r2_lines = read_fastq_record(r2_file, r2_path, next_record)
            if r1_lines is None and r2_lines is None:
                break
            if r1_lines is None or r2_lines is None:
                ended_path = r1_path if r1_lines is None else r2_path
                raise ValueError(
                    f"Paired FASTQ files have different record counts: "
                    f"{ended_path} ended before pair {next_record}."
                )

            r1_id = normalized_read_id(
                r1_lines[0], "1", r1_path, next_record
            )
            r2_id = normalized_read_id(
                r2_lines[0], "2", r2_path, next_record
            )
            if r1_id != r2_id:
                raise ValueError(
                    f"R1/R2 identifiers do not match at pair {next_record}: "
                    f"{r1_id!r} in {r1_path} versus {r2_id!r} in {r2_path}."
                )

            total_reads += 1

            # --- Read Filtering and Assignment ---
            # Only R1's sequence is examined. The original four lines from both
            # mates are retained for writing, including their line endings.
            seq = r1_lines[1].rstrip("\r\n")

            # An early short-read check. The later motif-window check is what
            # ensures the full motif-length substring is available.
            if len(seq) < 25:
                output_handles["UNASSIGNED"][0].writelines(r1_lines)
                output_handles["UNASSIGNED"][1].writelines(r2_lines)
                read_counts["UNASSIGNED"] += 1
                continue

            # Extract bases 3-5 using Python's zero-based, end-exclusive slice:
            # positions 2, 3, and 4 in `seq`.
            barcode = seq[2:5]

            # A barcode absent from the table cannot be assigned to a sample.
            if barcode not in barcode_map:
                output_handles["UNASSIGNED"][0].writelines(r1_lines)
                output_handles["UNASSIGNED"][1].writelines(r2_lines)
                read_counts["UNASSIGNED"] += 1
                continue

            # The assumed prefix length is five: two bases ("TC") plus the
            # barcode. This uses the prefix length to set the slice, but does
            # not compare seq[:5] with prefix; only the barcode slice above is
            # actually validated.
            prefix = "TC" + barcode
            motif_start = len(prefix)
            # Compare exactly one motif-length window at this fixed position.
            motif_subseq = seq[motif_start:motif_start + len(motif)]

            # A shorter sequence slice means the read ended before a full window
            # could be compared, so preserve the pair as unassigned.
            if len(motif_subseq) < len(motif):
                output_handles["UNASSIGNED"][0].writelines(r1_lines)
                output_handles["UNASSIGNED"][1].writelines(r2_lines)
                read_counts["UNASSIGNED"] += 1
                continue

            # Levenshtein distance counts substitutions, insertions, and
            # deletions needed to transform one string into the other.
            motif_distance = Levenshtein.distance(motif_subseq, motif)
            if motif_distance <= motif_max_mismatch:
                # Send both mates to the output associated with the R1 barcode.
                r1_out, r2_out = output_handles[barcode]
                r1_out.writelines(r1_lines)
                r2_out.writelines(r2_lines)
                read_counts[barcode] += 1
                if preview_counts[barcode] < retained_preview_limit:
                    preview_workbooks[barcode].worksheets[0].append(
                        (
                            preview_counts[barcode] + 1,
                            r1_lines[0].rstrip("\r\n"),
                            seq,
                            r1_lines[2].rstrip("\r\n"),
                            r1_lines[3].rstrip("\r\n"),
                            seq[:5],
                            barcode,
                            barcode_map[barcode],
                            motif_subseq,
                            motif_distance,
                            "RETAINED",
                            "Barcode known; motif distance within threshold",
                        )
                    )
                    preview_counts[barcode] += 1
            else:
                # Keep rejected pairs in the unassigned FASTQ files rather than
                # discarding them.
                output_handles["UNASSIGNED"][0].writelines(r1_lines)
                output_handles["UNASSIGNED"][1].writelines(r2_lines)
                read_counts["UNASSIGNED"] += 1

    # Finalize the staged FASTQ and workbook outputs before publishing results.
    close_outputs()
    for code, workbook in preview_workbooks.items():
        workbook.save(os.path.join(staging_dir, output_filenames[code][2]))
    for filenames in output_filenames.values():
        for filename in filenames:
            os.replace(
                os.path.join(staging_dir, filename),
                os.path.join(outdir, filename),
            )

finally:
    # Close any writers left open and remove only this run's staging directory.
    close_outputs()
    shutil.rmtree(staging_dir)

# --- Summary Statistics Output ---

# This summary is reached only if the input-processing block completed normally.
print("\nAssignment Statistics:")
for code in sorted(read_counts.keys()):
    count = read_counts[code]
    # Avoid division by zero for empty input. Each percentage is a share of
    # processed pairs, including the unassigned bucket.
    percent = (count / total_reads * 100) if total_reads > 0 else 0
    name = barcode_map.get(code, "UNASSIGNED")
    print(f"{name:20s}: {count:10d} reads ({percent:6.2f}%)")
print(f"\nTotal reads processed: {total_reads}")
print("\nRetained R1 preview workbooks:")
for code, name in barcode_map.items():
    print(
        f"{os.path.join(outdir, output_filenames[code][2])}: "
        f"{preview_counts[code]} entries"
    )

"""
Run requirements and output inventory:
- Install/import `rapidfuzz` and `openpyxl` in the Python environment before
  running.
- Put ABD03152017_S1_L001_R1_001.fastq.gz and
  ABD03152017_S1_L001_R2_001.fastq.gz in the "RAW DATA" folder beside this
  script. gzip.open decompresses them during processing; no manual extraction
  or additional uncompressed input copies are needed.
- The "TOPP2_BSA_demultiplexed" folder beside this script contains 20
  gzip-compressed FASTQ files: paired R1/R2 files for each of the nine samples,
  plus the two unassigned files.
- The same folder contains one XLSX workbook for each of the nine samples.
  Each workbook has the first 50 retained R1 records for that sample (or only
  the header if fewer than 50 records were retained), with the original FASTQ
  fields and the barcode/motif assignment details. Unassigned reads are omitted.
- A successful run replaces files with matching names after all input records
  have been validated. If validation or processing fails, the staging files
  are removed and existing results are left unchanged. Keep a backup if older
  results must be preserved after a successful run.
- An unassigned pair is one that is short, has a barcode not in the map, lacks
  a complete motif window, or whose fixed-window motif distance is too large.
"""


#RESULTS:

"""
Assignment Statistics:
AAA_TOPP2_SL2_r1    :     783544 reads (  4.06%)
AAG_TOPP2_SL2_r2    :     988250 reads (  5.13%)
ACA_TOPP2_SL2_r3    :     706840 reads (  3.67%)
CAA_BSA_r2          :    1075189 reads (  5.58%)
CAG_BSA_r3          :    2323175 reads ( 12.05%)
CCA_TOPP2_SL1_r1    :    1158961 reads (  6.01%)
CCG_BSA_r1          :    1101439 reads (  5.71%)
CGA_TOPP2_SL1_r3    :    1450293 reads (  7.52%)
CGC_TOPP2_SL1_r2    :    1724004 reads (  8.94%)
UNASSIGNED          :    7970504 reads ( 41.34%)
"""
