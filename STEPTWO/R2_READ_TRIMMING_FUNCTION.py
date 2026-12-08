"""
R2 read trimming workflow
=========================

IN THE SECOND STEP, DO NOT RUN THIS PROGRAM ALONE. IT, ALONG WITH 
R1_READ_TRIMMING_FUNCTION_TOPP2_BSA.py WILL BE CALLED BY
PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py

This program reads the 9 named, gzip-compressed R2 sample files produced by
STEPONE. It processes R2 only: it does not read or synchronize R1 records, and
it does not process STEPONE's unassigned reads. Each sample file is handled
independently.

Dependencies:
- Python standard library (`os`, `gzip`, `csv`, `time`, `concurrent.futures`)
- Biopython, for FASTQ parsing and writing
- RapidFuzz, for Levenshtein edit-distance calculations

For each FASTQ record, it keeps the sequence and per-base Phred quality scores
together and applies these operations in order:
1. Search for `VIRUS_5PRIME_CONSTANT`, allowing up to one Levenshtein edit
   (substitution, insertion, or deletion). If found, remove everything through
   the end of the matched sequence, including any bases before it. If absent,
   preserve the complete original record in an UNFOUND FASTQ and do not trim it.
2. Search the remaining sequence for `VIRUS_3PRIME_ADAPTOR_PARTIAL`, allowing
   the same one-edit tolerance. If found, keep only the sequence before the
   matched adaptor and discard the adaptor and everything after it.
3. Only if step 2 did not find its adaptor, search for `EcoRI_SITE_PLUS`, also
   allowing one edit. If found, keep sequence through the (possibly imperfect)
   "GAATTC" site at the start of that longer pattern and discard everything
   after it. If neither 3-prime pattern is found, keep the 5-prime-trimmed
   sequence in the normal output and record that no 3-prime marker was seen.
4. Apply every sequence slice to its per-base quality list as well, so each
   output base retains its original quality score.

The approximate matcher prefers the candidate with the fewest edits, then the
earliest location when candidates have equal edit distance. A one-edit limit is
deliberately conservative for short motifs, but any approximate match can still
be a false positive; inspect the validation CSVs when evaluating results.
Sequence alone cannot always distinguish an insertion at a motif boundary from
ordinary flanking sequence.

Outputs are written beside this script:
- One gzip-compressed *_R2_trim.fastq.gz per successfully processed sample.
- One gzip-compressed *_R2_unfound.fastq.gz per sample inside UNFOUND/,
  containing original records whose 5-prime constant was not found.
- One *_R2_validation.csv per sample, containing the first 100 record IDs and
  their trimming status and before/after sequences (not a complete per-read
  validation report).
- processing_log.txt, containing a completion or missing-file warning for
  each sample, per-sample counts of the observed 3-prime outcomes, and total
  elapsed time.

Existing outputs with the same names are overwritten. Missing inputs produce
warnings and are skipped rather than stopping the whole run. The program uses
up to 9 worker processes and retains each sample's complete trimmed record
collection in memory before writing it. Paths below are specific to the
original computing environment and must be changed when running elsewhere.
"""

# --- Imports ---
# `os` joins paths, creates the output directory, and checks write permission.
import os
# `gzip` streams compressed inputs and writes compressed FASTQ outputs.
import gzip
# `csv` writes the small before/after sequence report for each sample.
import csv
# Biopython parses FASTQ records and represents sequences for FASTQ writing.
from Bio import SeqIO
from Bio.Seq import Seq
# RapidFuzz measures bounded substitutions, insertions, and deletions in motifs.
from rapidfuzz.distance import Levenshtein
# `time` measures the total wall-clock processing time.
import time
# Independent sample files are processed concurrently in separate processes.
from concurrent.futures import ProcessPoolExecutor

# Author: Pontius, 11_17_2026

# --- Input and output locations ---
# These are absolute paths from the original computing environment. Update
# them (or replace them with command-line arguments/configuration) on another
# machine. This script reads only R2 files; it never opens their R1 mates.
input_dir = "/scratch/adownie/TOPP2/STEPONE/TOPP2_BSA_demultiplexed/"
# Keep this destination aligned with the folder containing this script. Files
# with matching output names are replaced by a subsequent successful run.
output_dir = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
# Create the destination if it does not exist; do not fail just because it
# already exists.
os.makedirs(output_dir, exist_ok=True)
# A 5-prime miss is a diagnostic case, not an ordinary trimmed read. Preserve
# those original FASTQ records here so their sequences and qualities are intact.
unfound_dir = os.path.join(output_dir, "UNFOUND")
os.makedirs(unfound_dir, exist_ok=True)
# Check write access before reading large input files. This is an early
# usability check; the operating system can still report a later write error.
if not os.access(output_dir, os.W_OK):
    raise PermissionError(f"Output directory is not writable: {output_dir}")
# Print a completion/warning message for each sample and the final elapsed
# time. Set False to silence these messages; the processing log is still made.
verbose = True

# --- Sequence motifs and trimming rules ---
# Levenshtein distance counts substitutions, insertions, and deletions. This is
# an absolute edit count, not a fraction of motif length: at most one base edit
# is accepted for each motif below.
MAX_MOTIF_EDIT_DISTANCE = 1
# 5-prime constant. If it is recognized anywhere in a read, remove the
# sequence from the read's beginning through the end of the matched window.
VIRUS_5PRIME_CONSTANT = "CTCGAGTGCGGCCGCAAGCTT"  # Includes "AAGCTT"
# Short 3-prime adaptor fragment. This rule takes priority over the longer
# EcoRI-containing fallback below; the adaptor and everything after it are
# removed, while sequence before it is retained.
VIRUS_3PRIME_ADAPTOR_PARTIAL = "GCTTGAATTCG"
# Longer fallback pattern: the EcoRI site followed by downstream viral
# sequence. Its presence is evidence for the 3-prime boundary; only sequence
# through the first "GAATTC" site is retained.
EcoRI_SITE_PLUS = "GAATTCGGATCCCCGAGCATCACACCTGA"  # Extended EcoRI site plus downstream virus sequence


def find_approximate_motif(seq, motif, max_distance=MAX_MOTIF_EDIT_DISTANCE):
    """Find a near-match anywhere in `seq`.

    Returns a 3-tuple `(start, end, distance)` for the selected match, or None
    if no candidate is within `max_distance`. `end` follows Python's
    end-exclusive slicing convention, so `seq[start:end]` is the matched read
    window.

    The seed search avoids computing edit distance at every possible sequence
    position. With `d` allowed edits, the motif is divided into `d + 1`
    non-empty pieces. At most `d` edits can disrupt at most `d` pieces, so at
    least one piece must remain unchanged. The function finds exact occurrences
    of those seed pieces, then checks nearby candidate windows. Candidate start
    positions can shift by up to `d` bases because insertions/deletions before
    a seed move it relative to the motif. Candidate window lengths range from
    `len(motif) - d` through `len(motif) + d`, accommodating deletions and
    insertions respectively.

    Candidates are ranked by edit distance first (so an exact match beats a
    one-edit match), then by earliest start position, then by window length
    closest to the motif length. This ranking helps preserve exact-match
    behavior and makes selection deterministic when multiple candidates exist.
    """
    # Guard the assumptions used below: every motif must contribute at least
    # one seed, and a negative edit allowance is not meaningful.
    if not motif:
        raise ValueError("Motif cannot be empty.")
    if max_distance < 0 or max_distance >= len(motif):
        raise ValueError("max_distance must be non-negative and shorter than motif.")

    # A match with at most `max_distance` edits can be shorter or longer than
    # the reference motif when the error is a deletion or insertion.
    min_window_length = len(motif) - max_distance
    max_window_length = len(motif) + max_distance
    seed_count = max_distance + 1
    # Different seeds can lead to the same candidate window; a set avoids
    # calculating that window's edit distance more than once.
    candidate_windows = set()

    for seed_index in range(seed_count):
        # Integer division partitions the motif into adjacent pieces of nearly
        # equal length. For the configured one-edit limit, there are two seeds.
        seed_start = seed_index * len(motif) // seed_count
        seed_end = (seed_index + 1) * len(motif) // seed_count
        seed = motif[seed_start:seed_end]
        search_from = 0

        # `str.find` is implemented in optimized native code. Advance one base
        # after each hit so overlapping seed occurrences are considered too.
        while True:
            seed_position = seq.find(seed, search_from)
            if seed_position == -1:
                break

            # If no indel preceded the seed, this is the candidate motif start.
            # Allow a +/- edit-distance offset for earlier insertions/deletions
            # that shifted the seed in the read.
            expected_start = seed_position - seed_start
            first_start = max(0, expected_start - max_distance)
            last_start = min(
                len(seq) - min_window_length,
                expected_start + max_distance,
            )
            for candidate_start in range(first_start, last_start + 1):
                # The actual matching window may differ in length from the
                # motif when accepted errors are insertions or deletions.
                for window_length in range(min_window_length, max_window_length + 1):
                    candidate_end = candidate_start + window_length
                    if candidate_end <= len(seq):
                        candidate_windows.add((candidate_start, candidate_end))
            search_from = seed_position + 1

    matches = []
    # RapidFuzz computes the Levenshtein distance between each read window and
    # the reference motif. A value of 0 is exact; 1 means one substitution,
    # insertion, or deletion. Discard candidates outside the configured limit.
    for start, end in candidate_windows:
        distance = Levenshtein.distance(seq[start:end], motif)
        if distance <= max_distance:
            matches.append((start, end, distance))

    # No seed-supported candidate met the edit-distance requirement.
    if not matches:
        return None

    # Prefer the fewest edits. If two alignments are equally close, choose the
    # earliest one; if they also start together, prefer the window nearest the
    # reference motif's length.
    return min(
        matches,
        key=lambda match: (
            match[2],
            match[0],
            abs((match[1] - match[0]) - len(motif)),
        ),
    )


def trim_r2_5prime_virus(seq, qual):
    """Remove the 5-prime viral constant and all sequence preceding it.

    `find_approximate_motif` returns a matched window's `end` index. Slicing
    both arrays from that index discards the viral constant and any upstream
    bases while preserving the original base-to-quality correspondence.

    Return None if the expected sequence was not recognized. This explicit
    result lets the caller distinguish a genuinely trimmed read from an
    unchanged read that would otherwise look like a successful trim.
    """
    match = find_approximate_motif(seq, VIRUS_5PRIME_CONSTANT)
    if match is not None:
        # The start index is not needed for this 5-prime rule; all sequence
        # before and including the recognized motif is removed.
        _, end, _ = match
        return seq[end:], qual[end:]

    # No boundary evidence means this read must be routed to UNFOUND, not
    # passed to later trimming stages as if the 5-prime trim had succeeded.
    return None


def trim_r2_3prime_adaptor(seq, qual):
    """Trim at the short adaptor, falling back to the longer EcoRI marker.

    For the short adaptor, keep the prefix before its match. If it is absent,
    the longer EcoRI-plus-virus pattern can establish the boundary; in that
    case keep through its initial GAATTC restriction site. Sequence and quality
    slices always use identical indices.

    The third return value reports which outcome occurred:
    `adaptor`, `ecori_fallback`, or `not_found`. A missing 3-prime marker is not
    by itself a reason to quarantine the read because the read may simply end
    before that marker was sequenced.
    """
    # Priority 1: the short virus adaptor. Stop before its matched window so
    # the adaptor itself and every base downstream of it are discarded.
    adaptor_match = find_approximate_motif(seq, VIRUS_3PRIME_ADAPTOR_PARTIAL)
    if adaptor_match is not None:
        start, _, _ = adaptor_match
        return seq[:start], qual[:start], "adaptor"

    # Priority 2: require the longer downstream pattern rather than treating
    # any isolated GAATTC occurrence as a trimming site.
    ecori_match = find_approximate_motif(seq, EcoRI_SITE_PLUS)
    if ecori_match is not None:
        start, end, _ = ecori_match
        site = "GAATTC"
        # The site is at the beginning of EcoRI_SITE_PLUS. Search only the
        # first six bases plus the possible one-base indel allowance, preventing
        # a later similar sequence from being mistaken for the boundary site.
        site_search_end = min(end, start + len(site) + MAX_MOTIF_EDIT_DISTANCE)
        site_match = find_approximate_motif(
            seq[start:site_search_end],
            site,
        )
        if site_match is None:
            # A full-pattern match should imply a recognizable leading site.
            # Raise rather than silently produce a misleading trim if that
            # invariant is ever broken by a future change to the patterns.
            raise ValueError("Matched EcoRI pattern did not contain a recognizable GAATTC site.")
        _, site_end, _ = site_match
        trim_end = start + site_end
        return seq[:trim_end], qual[:trim_end], "ecori_fallback"

    # Neither 3-prime marker was recognized. Keep the sequence after its
    # successful 5-prime trim, and report this outcome instead of quarantining.
    return seq, qual, "not_found"


def comprehensive_trim_r2(r2_seq, r2_qual):
    """Return trimmed sequence/qualities and the 3-prime outcome, or None.

    Order matters: the 3-prime search runs on sequence remaining after the
    5-prime constant and any preceding bases have been removed. If that first
    required boundary is absent, return None so the caller can preserve the
    original record in UNFOUND. Otherwise return `(sequence, qualities,
    three_prime_status)`.
    """
    five_prime_result = trim_r2_5prime_virus(r2_seq, r2_qual)
    if five_prime_result is None:
        return None

    trimmed_r2_seq, trimmed_r2_qual = five_prime_result
    return trim_r2_3prime_adaptor(trimmed_r2_seq, trimmed_r2_qual)


def process_r2_file(exp_r2_file):
    """Process one named sample input and write its two sample outputs.

    The worker returns a human-readable status string for the final log. Parsing
    or writing errors are not swallowed; they propagate to the parent process.
    """
    # Build the source path and use everything before `_R2` as the sample name.
    r2_path = os.path.join(input_dir, exp_r2_file)
    pair_name = os.path.basename(r2_path).split("_R2")[0]
    # The normal FASTQ contains reads with a recognized 5-prime boundary.
    # Original records without that required boundary go to UNFOUND instead.
    r2_validation_csv = os.path.join(output_dir, f"{pair_name}_R2_validation.csv")
    r2_trim_path = os.path.join(output_dir, f"{pair_name}_R2_trim.fastq.gz")
    # Derive this from the active output_dir so tests or callers that redirect
    # outputs also keep UNFOUND records inside that redirected directory.
    unfound_dir = os.path.join(output_dir, "UNFOUND")
    os.makedirs(unfound_dir, exist_ok=True)
    r2_unfound_path = os.path.join(
        unfound_dir, f"{pair_name}_R2_unfound.fastq.gz"
    )

    # At the Python-script level, a missing input is reported and skipped so
    # other sample tasks can continue. The SLURM launcher separately checks
    # for all nine required inputs before it starts this program.
    if not os.path.exists(r2_path):
        if verbose:
            print(f"Warning: File not found: {exp_r2_file}")
        return f"Warning: File not found: {exp_r2_file}"

    # Only the first 100 input records are included in the CSV. The existing
    # normal-output workflow accumulates trimmed records in memory; UNFOUND
    # records are written as they are read so they do not require a second
    # whole-sample list in memory.
    before_r2 = []
    trimmed_r2_records = []
    outcome_counts = {
        "five_prime_unfound": 0,
        "three_prime_adaptor": 0,
        "three_prime_ecori_fallback": 0,
        "three_prime_not_found": 0,
    }

    # Write UNFOUND to a temporary compressed file. Replace the previous
    # sample's UNFOUND output only after the input has parsed successfully.
    temporary_unfound_path = r2_unfound_path + ".tmp"
    try:
        # gzip.open decompresses as the file is read; no uncompressed copy is
        # made on disk. Biopython stores one numeric Phred score per base.
        with gzip.open(r2_path, "rt") as r2_handle, \
             gzip.open(temporary_unfound_path, "wt") as r2_unfound_out:
            for i, r2 in enumerate(SeqIO.parse(r2_handle, "fastq")):
                if "phred_quality" not in r2.letter_annotations:
                    raise ValueError(f"Missing quality scores for record {r2.id}.")

                # Save the original sequence and qualities before trimming.
                r2_seq_before = str(r2.seq)
                r2_qual_before = r2.letter_annotations["phred_quality"]

                result = comprehensive_trim_r2(
                    r2_seq_before,
                    r2_qual_before,
                )

                if result is None:
                    # The expected 5-prime boundary was not found. Write the
                    # untouched record (including original qualities) to
                    # UNFOUND and do not subject it to 3-prime trimming.
                    SeqIO.write(r2, r2_unfound_out, "fastq")
                    outcome_counts["five_prime_unfound"] += 1
                    if i < 100:
                        before_r2.append(
                            (r2.id, "UNFOUND_5PRIME", r2_seq_before, "")
                        )
                    continue

                trimmed_r2_seq, trimmed_r2_qual, three_prime_status = result
                outcome_counts[f"three_prime_{three_prime_status}"] += 1

                # A missing 3-prime marker is not a quarantine condition. The
                # sequence after its successful 5-prime trim remains in the
                # normal FASTQ, while this status makes that fact observable.
                if i < 100:
                    before_r2.append(
                        (
                            r2.id,
                            f"TRIMMED_3PRIME_{three_prime_status.upper()}",
                            r2_seq_before,
                            trimmed_r2_seq,
                        )
                    )

                # Sequence and qualities were sliced together by the trimming
                # helpers. Clear old annotations before replacing the sequence
                # length, then attach the corresponding updated quality list.
                r2.letter_annotations = {}
                r2.seq = Seq(trimmed_r2_seq)
                r2.letter_annotations["phred_quality"] = trimmed_r2_qual
                trimmed_r2_records.append(r2)

        # A complete read of the input succeeded; publish this run's UNFOUND
        # file. An empty valid gzip file means this sample had no 5-prime misses.
        os.replace(temporary_unfound_path, r2_unfound_path)
    except Exception:
        # Do not leave a partial UNFOUND file that could be mistaken for a
        # complete result. Re-raise the original parsing or I/O error.
        if os.path.exists(temporary_unfound_path):
            os.remove(temporary_unfound_path)
        raise

    # Write the small spot-check CSV only after input parsing succeeded. Any
    # previous CSV with this name is replaced.
    with open(r2_validation_csv, "w", newline="") as r2_val_out:
        writer = csv.writer(r2_val_out)
        writer.writerow(["ID", "Status", "Before", "After"])
        writer.writerows(before_r2)

    # Serialize every record as FASTQ and compress it directly to the output
    # path. Existing output with the same name is overwritten.
    with gzip.open(r2_trim_path, "wt") as r2_out:
        SeqIO.write(trimmed_r2_records, r2_out, "fastq")

    status_summary = (
        f"5prime_unfound: {outcome_counts['five_prime_unfound']}, "
        f"3prime_adaptor: {outcome_counts['three_prime_adaptor']}, "
        f"3prime_ecori_fallback: {outcome_counts['three_prime_ecori_fallback']}, "
        f"3prime_not_found: {outcome_counts['three_prime_not_found']}"
    )
    if verbose:
        print(f"Completed processing: {exp_r2_file} ({status_summary})")
    return f"Completed processing: {exp_r2_file} ({status_summary})"

if __name__ == "__main__":
    # This guard means importing functions for tests does not launch the full
    # workflow. The sample groups below are labels for readability only; both
    # groups receive exactly the same trimming rules.
    neg_control_r2_files = [
        "CCG_BSA_r1_R2.fastq.gz",
        "CAA_BSA_r2_R2.fastq.gz",
        "CAG_BSA_r3_R2.fastq.gz",
    ]
    experimental_r2_files = [
        "CCA_TOPP2_SL1_r1_R2.fastq.gz",
        "CGC_TOPP2_SL1_r2_R2.fastq.gz",
        "CGA_TOPP2_SL1_r3_R2.fastq.gz",
        "AAA_TOPP2_SL2_r1_R2.fastq.gz",
        "AAG_TOPP2_SL2_r2_R2.fastq.gz",
        "ACA_TOPP2_SL2_r3_R2.fastq.gz",
    ]

    # Process the nine explicitly named sample R2 files. The unassigned R2
    # FASTQ is deliberately excluded and is not discovered by directory scan.
    all_r2_files = neg_control_r2_files + experimental_r2_files

    # The log summarizes each task after the worker pool has finished.
    log_path = os.path.join(output_dir, "processing_log.txt")

    start_time = time.time()

    # Each sample is independent, so it can be processed in a separate worker.
    # Nine workers match the nine input tasks and the SLURM allocation. Each
    # worker can hold one sample's trimmed records in memory, in addition to
    # the parent process.
    max_workers = 9
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        # map schedules the sample tasks and yields results in input-list order,
        # even if workers finish in a different order.
        results = executor.map(process_r2_file, all_r2_files)

    # Exiting the context waits for all submitted worker tasks to finish.
    elapsed_time = round(time.time() - start_time, 2)

    # Record one completion/warning status per sample and the total duration.
    # Opening with "w" replaces the previous run's log.
    with open(log_path, "w") as log_file:
        log_file.write(f"Processing started...\n")
        log_file.writelines([f"{result}\n" for result in results])
        log_file.write(f"Finished processing. Total time: {elapsed_time} seconds\n")

    if verbose:
        print(f"Finished processing. Total time: {elapsed_time} seconds")

"""
Job ID: 39555434
Compute host: rome112
Started: Tue Dec  8 13:45:30 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
RapidFuzz: 2.11.1
Completed processing: CGC_TOPP2_SL1_r2_R2.fastq.gz (5prime_unfound: 12781, 3prime_adaptor: 49624, 3prime_ecori_fallback: 1480206, 3prime_not_found: 181393)
Completed processing: CCG_BSA_r1_R2.fastq.gz (5prime_unfound: 9765, 3prime_adaptor: 29362, 3prime_ecori_fallback: 638383, 3prime_not_found: 423929)
Completed processing: CAG_BSA_r3_R2.fastq.gz (5prime_unfound: 15374, 3prime_adaptor: 34347, 3prime_ecori_fallback: 1224870, 3prime_not_found: 1048584)
Completed processing: AAG_TOPP2_SL2_r2_R2.fastq.gz (5prime_unfound: 6292, 3prime_adaptor: 138983, 3prime_ecori_fallback: 365872, 3prime_not_found: 477103)
Completed processing: AAA_TOPP2_SL2_r1_R2.fastq.gz (5prime_unfound: 5444, 3prime_adaptor: 201106, 3prime_ecori_fallback: 170068, 3prime_not_found: 406926)
Completed processing: CGA_TOPP2_SL1_r3_R2.fastq.gz (5prime_unfound: 8762, 3prime_adaptor: 6123, 3prime_ecori_fallback: 1362506, 3prime_not_found: 72902)
Completed processing: ACA_TOPP2_SL2_r3_R2.fastq.gz (5prime_unfound: 5630, 3prime_adaptor: 54298, 3prime_ecori_fallback: 234948, 3prime_not_found: 411964)
Completed processing: CCA_TOPP2_SL1_r1_R2.fastq.gz (5prime_unfound: 10599, 3prime_adaptor: 4414, 3prime_ecori_fallback: 1026983, 3prime_not_found: 116965)
Completed processing: CAA_BSA_r2_R2.fastq.gz (5prime_unfound: 8329, 3prime_adaptor: 21774, 3prime_ecori_fallback: 490003, 3prime_not_found: 555083)
Finished processing. Total time: 442.57 seconds
Completed: Tue Dec  8 13:52:56 EST 2026
"""
