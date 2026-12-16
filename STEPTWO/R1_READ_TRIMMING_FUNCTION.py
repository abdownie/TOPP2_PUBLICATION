"""
R1 read trimming workflow
=========================

This standalone program reads the 9 named, gzip-compressed R1 sample files
produced by STEPONE. It does not read R2, combine mates, or process STEPONE's
unassigned reads. Each input is processed independently.

For paired-end analyses, use
`PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py` instead. This standalone program
cannot keep its output synchronized with R2 when only one mate passes trimming.

For each R1 record, the program:
1. Parses the FASTQ sequence and its Phred quality scores.
2. Searches at the expected 5-prime position for the configured constant
   sequence using RapidFuzz/Levenshtein distance. At most three total edits
   (substitutions, insertions, and/or deletions) are accepted. Reads without a
   match are not trimmed; they are preserved in UNFOUND for later inspection.
3. If the remaining sequence starts with "AAGC" (directional cloning adaptor),
   removes those four bases.
   Otherwise, prepends the complete "GAATTC" site from the cDNA-native EcoRI
   junction and assigns quality score 0 to those inserted bases.
4. At the three prime end of the R1 reads, the program removes the first 
   occurrence of "AAGCTTG" and everything after it, if found.
5. Writes the trimmed record, preserving the remaining quality scores.
6. Writes a companion R1 record with the viral coat-protein start segment
   retained before the same trimmed sequence. That embedded segment is matched
   with at most two edits, allowing its start to shift by up to three bases
   because of indels earlier in the constant prefix.
7. When called by the paired driver, retains up to 32 observed bases
   immediately after the viral segment as ``junction_probe`` metadata when an
   ``AAGC`` adaptor candidate was removed. Later reference alignment
   distinguishes a true adaptor from native cDNA that begins with the same
   motif.

Outputs are written beside this script:
- One gzip-compressed *_R1_trim.fastq.gz file for each successfully processed
  input sample.
- One gzip-compressed *_R1_trim_with_virus.fastq.gz companion per sample,
  containing the viral translation-start segment and the trimmed R1 sequence.
  When the adaptor is absent, the trimmed insert contains the full EcoRI site.
  The companion omits that synthesized copy because the viral segment already
  supplies the shared junction site.
- One *_R1_validation.csv per sample, containing the first 100 record IDs,
  their match status, and before/trimmed/virus-retained sequences.
- One gzip-compressed *_R1_unfound.fastq.gz per sample inside UNFOUND/,
  containing original records whose constant prefix or viral segment could
  not be confidently located.
- processing_log.txt, containing each worker's result and elapsed run time.

The program uses up to 18 worker processes and streams all FASTQ outputs to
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
# RapidFuzz provides the Levenshtein edit-distance calculation used for bounded
# substitutions, insertions, and deletions at short R1 trimming motifs.
from rapidfuzz.distance import Levenshtein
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
output_dir = "/scratch/adownie/TOPP2/STEPTWO/TOPP2_BSA/A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/"
# Reserved for a future threshold-based filter. It is not referenced below.
threshold = 0.20

# Print a completion message for each worker and the final elapsed time.
verbose = True

# --- Sequence layout and trimming settings ---
# Expected start-of-read layout:
#   [2 leading bases] [3-base sample barcode] [known constant sequence]
# The first two bases are not required to equal "tc"; this value is retained
# as a description/reference, and only its length contributes to the layout.
PREFIX_START = "tc"
# The barcode varies by sample, so its content is not searched here. We assume
# it occupies exactly three bases between the leading bases and the constant.
BARCODE_LENGTH = 3
# CONSTANT_PREFIX is the primary sequence landmark for the expected 5-prime
# layout. It must start immediately after the two leading bases and barcode;
# no fixed-length fallback is used if it fails to match.
CONSTANT_PREFIX = "GGAGCTGTCGTATTCCAGTCAGGTGTGATGCTCGGGGATCCGAATTC"
# Reference total length of the expected leading layout. This is informational
# only: trimming uses a sequence match and never slices this many bases blindly.
PREFIX_TOTAL_LENGTH = len(PREFIX_START) + BARCODE_LENGTH + len(CONSTANT_PREFIX)
# With two leading bases and a three-base barcode, the constant sequence is
# expected to begin at zero-based index 5 in each read.
CONSTANT_PREFIX_START_IN_READ = len(PREFIX_START) + BARCODE_LENGTH
# VIRUS_TRANSLATION_START is contained within CONSTANT_PREFIX. It is matched
# separately only to extract the observed viral segment for the companion
# FASTQ; a failed match sends the read to UNFOUND rather than extracting bases
# at an assumed fixed offset.
VIRUS_TRANSLATION_START = "ATGCTCGGGGATCCGAATTC" #T7 virus coat protein start 
# codon and downstream sequence encodes, MLGDPNS
# `.index()` searches inside CONSTANT_PREFIX; defining the motif above alone
# would not make it present there.
VIRUS_START_IN_READ = (
    CONSTANT_PREFIX_START_IN_READ
    + CONSTANT_PREFIX.index(VIRUS_TRANSLATION_START)
)
# Levenshtein edit distance is an absolute operation count. One substitution,
# one insertion, and one deletion each cost one; a read can combine operation
# types so long as their total does not exceed the limit for that motif.
# These thresholds are independent rather than one shared allowance.
MAX_CONSTANT_PREFIX_EDIT_DISTANCE = 3
MAX_VIRUS_TRANSLATION_START_EDIT_DISTANCE = 2
# The short adaptor and terminal motifs retain a stricter one-edit allowance.
MAX_MOTIF_EDIT_DISTANCE = 1
# Complete EcoRI site reconstituted when the optional adaptor is absent.
ECORI_SITE = "GAATTC"
# Adaptor expected immediately after the fixed prefix.
ADAPTOR_PATTERN = "AAGC"
JUNCTION_PROBE_LENGTH = 32
# Terminal 3-prime motif removed with everything following it.
THREE_PRIME_MOTIF = "AAGCTTGCGG"
THREE_PRIME_PAIR_ANCHOR = "AAGCTTGCGGCCGCACTCGAG"
MIN_PAIRED_BOUNDARY_OVERLAP = 25
MIN_PAIRED_BOUNDARY_IDENTITY = 0.90
MAX_PAIRED_BOUNDARY_CONTEXT = 50


def find_approximate_motif(seq, motif, max_distance=MAX_MOTIF_EDIT_DISTANCE):
    """Find an approximate occurrence of `motif` anywhere in `seq`.

    Exact seed pieces locate likely candidate windows, avoiding edit-distance
    calculations at every base. With at most `d` edits, at least one of `d+1`
    seed pieces must remain unchanged, so a full search of candidates derived
    from those seeds remains complete for the bounded edit allowance.
    Candidate window lengths range from `len(motif)-d` through `len(motif)+d`,
    accommodating a deletion or insertion. RapidFuzz/Levenshtein counts
    substitutions, insertions, and deletions as absolute edit operations.

    The result is `(start, end, distance)`. Candidates are ranked by fewest
    edits, earliest start position, and closest window length to the motif.
    """
    if not motif:
        raise ValueError("Motif cannot be empty.")
    if max_distance < 0 or max_distance >= len(motif):
        raise ValueError("max_distance must be non-negative and shorter than motif.")

    # A deletion makes the read-side match shorter; an insertion makes it
    # longer. Testing this length range is necessary for indel tolerance.
    min_window_length = len(motif) - max_distance
    max_window_length = len(motif) + max_distance
    # With d allowed edits, split the reference into d+1 nonempty seeds. At
    # most d seeds can be disrupted by edits, so one seed must remain exact.
    seed_count = max_distance + 1
    candidate_windows = set()

    for seed_index in range(seed_count):
        # Integer division partitions the motif into adjacent, near-equal
        # pieces. The matching read position for a seed proposes a likely
        # motif start; nearby offsets account for indels before that seed.
        seed_start = seed_index * len(motif) // seed_count
        seed_end = (seed_index + 1) * len(motif) // seed_count
        seed = motif[seed_start:seed_end]
        search_from = 0

        while True:
            seed_position = seq.find(seed, search_from)
            if seed_position == -1:
                break

            # A preceding insertion or deletion can shift a seed by up to d
            # bases. This bound also limits the candidate region to nearby reads.
            expected_start = seed_position - seed_start
            first_start = max(0, expected_start - max_distance)
            last_start = min(
                len(seq) - min_window_length,
                expected_start + max_distance,
            )
            for candidate_start in range(first_start, last_start + 1):
                for window_length in range(
                    min_window_length,
                    max_window_length + 1,
                ):
                    candidate_end = candidate_start + window_length
                    if candidate_end <= len(seq):
                        candidate_windows.add((candidate_start, candidate_end))
            search_from = seed_position + 1

    # Seeds only nominate candidate windows. RapidFuzz verifies each candidate
    # against the complete motif, so a seed hit alone can never cause trimming.
    matches = []
    for start, end in candidate_windows:
        distance = Levenshtein.distance(seq[start:end], motif)
        if distance <= max_distance:
            matches.append((start, end, distance))

    if not matches:
        return None

    # Stable tie-breaking makes repeated runs choose the same alignment even
    # when a repeated sequence yields multiple windows with equal edit count.
    return min(
        matches,
        key=lambda match: (
            match[2],
            match[0],
            abs((match[1] - match[0]) - len(motif)),
        ),
    )


def find_approximate_prefix(seq, motif, max_distance=MAX_MOTIF_EDIT_DISTANCE):
    """Check position-zero windows only for the 5-prime adaptor.

    Unlike a 3-prime motif, this boundary must not match somewhere inside the
    insert. Candidate lengths include one shorter and one longer base for a
    possible insertion or deletion, and only the first bases are evaluated.
    """
    if not motif:
        raise ValueError("Motif cannot be empty.")
    if max_distance < 0 or max_distance >= len(motif):
        raise ValueError("max_distance must be non-negative and shorter than motif.")

    # This boundary must be at base zero, so unlike find_approximate_motif()
    # it compares only windows beginning at zero and never searches the insert.
    candidates = []
    for window_length in range(
        len(motif) - max_distance,
        len(motif) + max_distance + 1,
    ):
        distance = Levenshtein.distance(seq[:window_length], motif)
        if distance <= max_distance:
            candidates.append((window_length, distance))

    if not candidates:
        return None

    window_length, distance = min(
        candidates,
        key=lambda candidate: (
            candidate[1],
            abs(candidate[0] - len(motif)),
            candidate[0],
        ),
    )
    return 0, window_length, distance


def find_expected_window(seq, motif, expected_start, max_distance,
                         start_tolerance=0):
    """Find an approximate motif near an expected fixed-prefix position.

    Unlike `find_approximate_motif`, this does not search arbitrary locations.
    `max_distance` is the allowed number of substitutions, insertions, and
    deletions within the motif. `start_tolerance` separately controls how far
    the candidate start may shift from the expected location. This distinction
    lets upstream indels shift an internal motif without relaxing its own
    edit-distance limit.

    Candidate window lengths span motif length +/- `max_distance`. Matches are
    ranked by edit distance, proximity to the expected start, then window
    length.
    """
    if not motif:
        raise ValueError("Motif cannot be empty.")
    if max_distance < 0 or max_distance >= len(motif):
        raise ValueError("max_distance must be non-negative and shorter than motif.")
    if start_tolerance < 0:
        raise ValueError("start_tolerance must be non-negative.")

    # Unlike find_approximate_motif(), this checks a small, known location
    # rather than searching the whole read. For the constant prefix,
    # start_tolerance is zero because the two leading bases and three-base
    # barcode have a fixed total length. For the embedded viral motif, it is
    # three to allow for up to three upstream indels in the constant prefix.
    matches = []
    min_window_length = len(motif) - max_distance
    max_window_length = len(motif) + max_distance
    first_start = max(0, expected_start - start_tolerance)
    last_start = expected_start + start_tolerance

    # For every permitted start, compare every plausible read-window length.
    # RapidFuzz's distance decides whether the observed window is close enough;
    # all edits are counted together against max_distance.
    for start in range(first_start, last_start + 1):
        for window_length in range(
            min_window_length,
            max_window_length + 1,
        ):
            end = start + window_length
            if end > len(seq):
                continue
            distance = Levenshtein.distance(seq[start:end], motif)
            if distance <= max_distance:
                matches.append((start, end, distance))

    if not matches:
        return None

    # Prefer the alignment with the fewest edits. If tied, prefer the expected
    # start and then a window length closest to the reference motif.
    return min(
        matches,
        key=lambda match: (
            match[2],
            abs(match[0] - expected_start),
            abs((match[1] - match[0]) - len(motif)),
        ),
    )

def _trim_r1_5prime_adaptor(seq, qual):
    """Trim after a matched constant prefix, or return None if it is absent.

    The sequence and quality arrays are sliced in parallel so each retained
    base keeps its original quality. If the adaptor is absent, the complete
    `GAATTC` EcoRI site is prepended with synthetic Phred scores of 0. The
    expected constant prefix must be recognized first; no fixed-length
    fallback is used because that could discard biological sequence. The
    result also records whether the EcoRI site was synthesized.
    """
    # The first five bases have a known layout (two leading bases plus a
    # three-base barcode), so keep the prefix start anchored at index 5. Allow
    # up to three total edits within the constant itself; indels change its end.
    # If RapidFuzz cannot confirm this sequence at that location, return None.
    # This is deliberately not replaced by a fixed-length cut.
    constant_match = find_expected_window(
        seq,
        CONSTANT_PREFIX,
        CONSTANT_PREFIX_START_IN_READ,
        max_distance=MAX_CONSTANT_PREFIX_EDIT_DISTANCE,
    )
    if constant_match is None:
        return None

    # The end returned by the match is exclusive. Because it reflects the
    # observed window length, this slice correctly handles in/dels in the
    # constant sequence while applying the identical boundary to qualities.
    _, prefix_end, _ = constant_match

    trimmed_seq = seq[prefix_end:]
    trimmed_qual = qual[prefix_end:]

    # Once the constant is removed, check for the cloning adaptor only at the
    # new beginning of the sequence. At most one edit is accepted here.
    # An insertion/deletion can change its matched length, so use the returned
    # end index for both sequence and quality arrays.
    adaptor_match = find_approximate_prefix(trimmed_seq, ADAPTOR_PATTERN)
    if adaptor_match is None:
        # Preserve the script's prior fallback when this optional adaptor is
        # absent: insert the complete EcoRI site and mark its synthetic
        # quality values as zero. This fallback applies only to the adaptor,
        # not to the required constant prefix.
        return (
            ECORI_SITE + trimmed_seq,
            [0] * len(ECORI_SITE) + trimmed_qual,
            True,
        )
    _, adaptor_end, _ = adaptor_match
    return trimmed_seq[adaptor_end:], trimmed_qual[adaptor_end:], False


def trim_r1_5prime_adaptor(seq, qual):
    """Trim the 5-prime adaptor while preserving the original two-value result."""
    trimmed = _trim_r1_5prime_adaptor(seq, qual)
    if trimmed is None:
        return None
    return trimmed[:2]


def trim_r1_3prime_aagcttgcgg(seq, qual):
    """Remove the earliest approximate terminal motif and later bases."""
    # The helper searches the read for the earliest motif within one edit.
    # A match indicates the beginning of the region to discard; the motif
    # itself is excluded by using its start as the slice end.
    match = find_approximate_motif(seq, THREE_PRIME_MOTIF)
    if match is not None:
        start, _, _ = match
        # Applying the same slice to sequence and qualities preserves their
        # one-to-one relationship after trimming.
        return seq[:start], qual[:start]
    return seq, qual


def _comprehensive_trim_r1(r1_seq, r1_qual):
    """Trim R1 and report whether the complete EcoRI site was synthesized.

    Return None for an unmatched prefix; otherwise return the trimmed sequence,
    qualities, and the synthetic-site flag.
    """
    trimmed = _trim_r1_5prime_adaptor(r1_seq, r1_qual)
    if trimmed is None:
        return None
    trimmed_r1_seq, trimmed_r1_qual, synthetic_site = trimmed
    trimmed_r1_seq, trimmed_r1_qual = trim_r1_3prime_aagcttgcgg(trimmed_r1_seq, trimmed_r1_qual)
    return trimmed_r1_seq, trimmed_r1_qual, synthetic_site


def comprehensive_trim_r1(r1_seq, r1_qual):
    """Run the trimming stages in order, or return None for an unmatched prefix."""
    trimmed = _comprehensive_trim_r1(r1_seq, r1_qual)
    if trimmed is None:
        return None
    return trimmed[:2]


def comprehensive_trim_r1_with_virus_and_junction(r1_seq, r1_qual):
    """Build trimmed outputs and retain a short raw junction probe.

    A normal trim requires a constant-prefix match. The companion additionally
    requires a separate match to the embedded viral sequence; either failure
    routes the original read to UNFOUND rather than producing a partly
    sequence-validated result. The probe is retained only when the boundary
    looked like the adaptor, so downstream reference alignment can distinguish
    that adaptor from native cDNA that begins with the same bases.
    """
    trimmed = _comprehensive_trim_r1(r1_seq, r1_qual)
    if trimmed is None:
        return None
    trimmed_seq, trimmed_qual, synthetic_site = trimmed

    virus_result = _build_virus_companion(
        r1_seq,
        r1_qual,
        trimmed_seq,
        trimmed_qual,
        synthetic_site,
    )
    if virus_result is None:
        return None
    with_virus, with_virus_qual, junction_probe = virus_result
    return trimmed_seq, trimmed_qual, with_virus, with_virus_qual, junction_probe


def comprehensive_trim_r1_with_paired_mate(
    r1_seq, r1_qual, r2_seq, r2_virus_constant
):
    """Trim R1 and require paired evidence before removing its 3-prime flank.

    A candidate must match the complete viral flank and agree with the
    reverse-complemented R2 prefix over at least 25 bases at 90% identity.
    Unconfirmed candidates are retained and reported instead of being clipped.
    """
    trimmed = _trim_r1_5prime_adaptor(r1_seq, r1_qual)
    if trimmed is None:
        return None
    trimmed_seq, trimmed_qual, synthetic_site = trimmed
    trimmed_seq, trimmed_qual, boundary_status = trim_r1_3prime_with_mate(
        trimmed_seq,
        trimmed_qual,
        r2_seq,
        r2_virus_constant,
    )
    virus_result = _build_virus_companion(
        r1_seq,
        r1_qual,
        trimmed_seq,
        trimmed_qual,
        synthetic_site,
    )
    if virus_result is None:
        return None
    with_virus, with_virus_qual, junction_probe = virus_result
    return (
        trimmed_seq,
        trimmed_qual,
        with_virus,
        with_virus_qual,
        junction_probe,
        boundary_status,
    )


def trim_r1_3prime_with_mate(seq, qual, r2_seq, r2_virus_constant):
    """Trim the R1 flank when its downstream context matches R2.

    Compare sequence starting at the R1 candidate with the reverse complement
    of the R2 segment ending at its matched 5-prime viral constant.
    """
    anchor = str(Seq(r2_virus_constant).reverse_complement())
    match = find_approximate_motif(
        seq,
        anchor,
        max_distance=2,
    )
    if match is None:
        return seq, qual, "not_found"

    r2_match = find_approximate_motif(r2_seq, r2_virus_constant)
    if r2_match is None:
        return seq, qual, "unconfirmed"

    start, end, _ = match
    _, r2_end, _ = r2_match
    context_length = min(
        MAX_PAIRED_BOUNDARY_CONTEXT,
        len(seq) - start,
        r2_end,
    )
    if context_length < MIN_PAIRED_BOUNDARY_OVERLAP:
        return seq, qual, "unconfirmed"

    r1_context = seq[start:start + context_length]
    r2_context = str(
        Seq(r2_seq[r2_end - context_length:r2_end]).reverse_complement()
    )
    if not paired_context_matches(r1_context, r2_context):
        return seq, qual, "unconfirmed"
    return seq[:start], qual[:start], "pair_confirmed"


def paired_context_matches(first, second):
    """Check that paired boundary context meets the configured overlap limits."""
    compared_length = max(len(first), len(second))
    if compared_length == 0:
        return False
    edit_distance = Levenshtein.distance(first, second)
    aligned_bases = compared_length - edit_distance
    identity = aligned_bases / compared_length
    return (
        aligned_bases >= MIN_PAIRED_BOUNDARY_OVERLAP
        and identity >= MIN_PAIRED_BOUNDARY_IDENTITY
    )


def _build_virus_companion(
    r1_seq, r1_qual, trimmed_seq, trimmed_qual, synthetic_site
):
    """Build the virus-retained read and raw junction probe."""
    virus_match = find_expected_window(
        r1_seq,
        VIRUS_TRANSLATION_START,
        VIRUS_START_IN_READ,
        max_distance=MAX_VIRUS_TRANSLATION_START_EDIT_DISTANCE,
        start_tolerance=MAX_CONSTANT_PREFIX_EDIT_DISTANCE,
    )
    if virus_match is None:
        return None

    virus_start, viral_end, _ = virus_match
    viral_seq = r1_seq[virus_start:viral_end]
    viral_qual = r1_qual[virus_start:viral_end]
    companion_seq = trimmed_seq
    companion_qual = trimmed_qual
    if synthetic_site:
        companion_seq = trimmed_seq[len(ECORI_SITE):]
        companion_qual = trimmed_qual[len(ECORI_SITE):]
    return (
        viral_seq + companion_seq,
        viral_qual + companion_qual,
        (
            r1_seq[
                viral_end:viral_end + JUNCTION_PROBE_LENGTH
            ].upper()
            if not synthetic_site
            else "none"
        ),
    )


def comprehensive_trim_r1_with_virus(r1_seq, r1_qual):
    """Build the normal and virus-retained outputs, preserving the old API."""
    result = comprehensive_trim_r1_with_virus_and_junction(r1_seq, r1_qual)
    return None if result is None else result[:4]


def process_r1_file(exp_r1_file):
    """Trim one sample FASTQ and write both R1 variants and a sample report."""
    os.makedirs(output_dir, exist_ok=True)
    if not os.access(output_dir, os.W_OK):
        raise PermissionError(f"Output directory is not writable: {output_dir}")

    # Derive a stable sample name from the standard *_R1 filename. Each sample
    # gets its own outputs; unmatched reads go into the shared UNFOUND folder.
    r1_path = os.path.join(input_dir, exp_r1_file)
    pair_name = os.path.basename(r1_path).split("_R1")[0]
    r1_validation_csv = os.path.join(output_dir, f"{pair_name}_R1_validation.csv")
    r1_trim_path = os.path.join(output_dir, f"{pair_name}_R1_trim.fastq.gz")
    r1_trim_with_virus_path = os.path.join(
        output_dir, f"{pair_name}_R1_trim_with_virus.fastq.gz"
    )
    unfound_dir = os.path.join(output_dir, "UNFOUND")
    os.makedirs(unfound_dir, exist_ok=True)
    r1_unfound_path = os.path.join(
        unfound_dir, f"{pair_name}_R1_unfound.fastq.gz"
    )

    # Missing names are reported as warnings rather than raised exceptions.
    # This lets the worker pool continue, but means the log must be checked.
    if not os.path.exists(r1_path):
        if verbose:
            print(f"Warning: File not found: {exp_r1_file}")
        return f"Warning: File not found: {exp_r1_file}"

    # The validation CSV is deliberately only a small inspection sample. FASTQ
    # records are written as they are read, so this worker does not need to hold
    # a whole sample in memory.
    before_r1 = []
    # Write temporary files first. They replace the visible outputs only after
    # the complete input has been parsed and all writes have succeeded.
    temporary_trim_path = r1_trim_path + ".tmp"
    temporary_virus_path = r1_trim_with_virus_path + ".tmp"
    temporary_unfound_path = r1_unfound_path + ".tmp"
    matched_count = 0
    unfound_count = 0

    # Stream-decompress and parse one record at a time. Biopython stores one
    # numeric Phred quality score per sequence base in `letter_annotations`.
    try:
        with gzip.open(r1_path, "rt") as r1_handle, \
             gzip.open(temporary_trim_path, "wt") as r1_out, \
             gzip.open(temporary_virus_path, "wt") as r1_virus_out, \
             gzip.open(temporary_unfound_path, "wt") as r1_unfound_out:
            for i, r1 in enumerate(SeqIO.parse(r1_handle, "fastq")):
                if "phred_quality" not in r1.letter_annotations:
                    raise ValueError(f"Missing quality scores for record {r1.id}.")

                # Preserve the input sequence and qualities before trimming.
                # The sequence is converted to str for the string matching;
                # the quality list is retained so the same slices can be used.
                r1_seq_before = str(r1.seq)
                r1_qual_before = r1.letter_annotations["phred_quality"]

                trimmed = comprehensive_trim_r1_with_virus(
                    r1_seq_before,
                    r1_qual_before,
                )

                if trimmed is None:
                    # Preserve the complete original record and its quality
                    # scores so unmatched reads can be inspected later. Do not
                    # write an empty or partially trimmed version to outputs.
                    SeqIO.write(r1, r1_unfound_out, "fastq")
                    unfound_count += 1
                    # The CSV samples the first 100 input reads, not the first
                    # 100 matched reads; therefore it can show UNFOUND cases.
                    if i < 100:
                        before_r1.append(
                            (r1.id, "UNFOUND", r1_seq_before, "", "")
                        )
                    continue

                (
                    trimmed_r1_seq,
                    trimmed_r1_qual,
                    viral_r1_seq,
                    viral_r1_qual,
                ) = trimmed
                matched_count += 1

                # Save representative examples for the CSV, not every read.
                if i < 100:
                    before_r1.append(
                        (
                            r1.id,
                            "MATCHED",
                            r1_seq_before,
                            trimmed_r1_seq,
                            viral_r1_seq,
                        )
                    )

                # Biopython requires clearing per-letter annotations before changing
                # sequence length. Reattach the quality values sliced by the
                # trimming functions so each output base keeps its original score.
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
        # If parsing or writing fails, the except block below removes temporary
        # files and re-raises the error rather than reporting false success.
        os.replace(temporary_trim_path, r1_trim_path)
        os.replace(temporary_virus_path, r1_trim_with_virus_path)
        os.replace(temporary_unfound_path, r1_unfound_path)
    except Exception:
        for temporary_path in (
            temporary_trim_path,
            temporary_virus_path,
            temporary_unfound_path,
        ):
            if os.path.exists(temporary_path):
                os.remove(temporary_path)
        raise

    # Write a compact audit sample after all FASTQ output has completed. For
    # UNFOUND records, After and With_Virus are blank because no trim was made.
    with open(r1_validation_csv, "w", newline="") as r1_val_out:
        writer = csv.writer(r1_val_out)
        writer.writerow(["ID", "Status", "Before", "After", "With_Virus"])
        writer.writerows(before_r1)

    if verbose:
        print(
            f"Completed processing: {exp_r1_file} "
            f"(matched: {matched_count}, unfound: {unfound_count})"
        )
    return (
        f"Completed processing: {exp_r1_file} "
        f"(matched: {matched_count}, unfound: {unfound_count})"
    )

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

    # Independent sample files can be processed in parallel. There are nine
    # tasks, so at most nine workers will do useful work even though the pool
    # limit is 18. Each worker streams records rather than buffering a sample.
    max_workers = 18  # Adjust workers as needed for optimal performance
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        # map preserves the configured sample order in the result messages.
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

"""
Job ID: 39555428
Compute host: rome112
Started: Tue Dec  8 13:29:35 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Biopython: 1.77
Completed processing: ACA_TOPP2_SL2_r3_R1.fastq.gz (matched: 706221, unfound: 619)
Completed processing: CGA_TOPP2_SL1_r3_R1.fastq.gz (matched: 1449204, unfound: 1089)
Completed processing: CAA_BSA_r2_R1.fastq.gz (matched: 1073175, unfound: 2014)
Completed processing: AAA_TOPP2_SL2_r1_R1.fastq.gz (matched: 783027, unfound: 517)
Completed processing: CCG_BSA_r1_R1.fastq.gz (matched: 1099246, unfound: 2193)
Completed processing: CCA_TOPP2_SL1_r1_R1.fastq.gz (matched: 1157411, unfound: 1550)
Completed processing: AAG_TOPP2_SL2_r2_R1.fastq.gz (matched: 987625, unfound: 625)
Completed processing: CGC_TOPP2_SL1_r2_R1.fastq.gz (matched: 1722331, unfound: 1673)
Completed processing: CAG_BSA_r3_R1.fastq.gz (matched: 2319867, unfound: 3308)
Finished processing. Total time: 615.74 seconds
Completed: Tue Dec  8 13:39:51 EST 2026
"""