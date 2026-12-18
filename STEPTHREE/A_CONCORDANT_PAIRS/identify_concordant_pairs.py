#!/usr/bin/env python3
"""Identify concordant paired reads and reconstruct their Arabidopsis cDNA.

Overview
========
This is STEPTHREE Stage A of the TOPP2 analysis. It compares paired-end reads from
the BSA-filtered FASTA files with Arabidopsis thaliana transcript sequences.
The goal is to retain read pairs whose alignments support one compatible
transcript location, then reconstruct the sequence between the aligned ends
from the reference transcript. Alignments are performed at the nucleotide level;
translation is a separate, later stage. Similar transcript isoforms can
remain indistinguishable, so selection is not proof of transcript identity.

This script encodes an experiment-specific library orientation assumption:
R1 aligns to the transcript's plus strand and R2 aligns to its minus strand.
After the junction correction described below, R1 must start no farther
downstream than R2. Confirm this assumption before reusing the script for a
library prepared with a different orientation.

Processing outline
==================
1. Find each ``UNIQUE_filtered_*_R1_trim.fasta*`` file in the input directory
   and derive its R2 mate's name. Read both FASTAs in lockstep. A missing mate,
   a record-count mismatch, or a read-ID mismatch is an error rather than a
   reason to silently discard or mis-pair records.
2. Read the reference FASTA into memory. The first FASTA header token is the
   transcript ID; IDs must be unique and sequences must be nonempty.
3. Build a nucleotide BLAST database from the reference with ``makeblastdb``.
   If the reference is gzip-compressed, it is decompressed into a temporary
   directory for database construction. BLAST database files are written next
   to the reference, so that directory must be writable. Existing database
   files at the same prefix are rebuilt.
4. For one sample at a time, assign short query IDs to distinct read
   sequences. A sequence repeated among the sample's read pairs is searched
   once, and its hits are reused for every pair containing that sequence.
5. Run ``blastn`` against the transcript database (E-value 1e-10, DUST enabled,
   at most 1,000 targets and one HSP per query/target). Retain reported hits
   meeting both the minimum percent identity and minimum query-coverage
   thresholds. Coverage is the aligned query-coordinate span divided by query
   length, not a combined coverage of multiple HSPs. For each transcript and
   alignment strand, keep the strongest hit (bit score, then query coverage,
   then identity). Other positions on that transcript/strand are not tested.
6. Candidate pairs require an R1 plus-strand and R2 minus-strand hit on the
   same transcript. Their starts must be ordered, allowing a provisional
   four-base R1 shift when a junction candidate exists. Rank candidates by
   combined bit score, then combined identity and coverage; after junction
   classification, reject the selected pair if its corrected starts are
   incompatible. Overlapping alignments are allowed. The code does not try
   the next-ranked transcript if the selected candidate fails that final check.
7. A probe of ``none`` is classified as adaptor absent without a reference
   comparison. For other probes, compare the selected transcript under two
   hypotheses: the first four probe bases are an AAGC adaptor, or they are
   native transcript bases removed during trimming. The probe must start with
   exact ``AAGC`` and contain at least 16 bases; each usable comparison needs
   at least 12 bases. A hypothesis is accepted at at most 10% Levenshtein
   error if the alternative is unavailable or has at least 5 percentage
   points more error. Otherwise the status is ``ambiguous``.
8. Use the corrected transcript interval spanning both alignments to construct
   the insert. This fills gaps from the reference, not from observed reads,
   and does not preserve read variants or unaligned read ends. Prefix the
   interval with the 20-nt viral leader, whose final ``GAATTC`` is the shared
   EcoRI junction, and add ``AAGC`` only for status ``present``. For an
   ambiguous candidate, no adaptor is added and the interval is extended four
   bases upstream if possible; this is a provisional representation, not a
   resolved junction. The header records ``viral_adaptor`` for later review.

Inputs and defaults
===================
By default, paths are derived from this script's location, not from the
current working directory:

* Input reads:
  ``STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA``
* Reference transcriptome:
  ``STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz``
* Outputs:
  this script's ``RESULTS`` subdirectory

The reference is the Araport11 cDNA FASTA. This stage does not read a GFF3 or
separate UTR FASTA. Use the same cDNA reference in downstream stages that
interpret transcript IDs and coordinates.

Dependencies and running
========================
Requires Python 3, Biopython, and the BLAST+ executables ``makeblastdb`` and
``blastn`` on ``PATH``. The SLURM wrapper loads the cluster's BLAST+ module and
checks these dependencies before starting the analysis. For a direct run on
the MCC, initialize the cluster environment and load the same module first:

    module load ncbi-rmblastn-2.11.0-gcc-9.3.0-httrwxx
    python3 identify_concordant_pairs.py

Use ``python3 identify_concordant_pairs.py --help`` to see all options.
Defaults are 90 percent identity, 80 percent query coverage, and one BLAST
thread. The SLURM wrapper passes its allocated CPU count as the thread count.

Results and interpretation
==========================
For each input sample, the script writes:

* ``concordant_<sample>.fasta.gz``: accepted reference-reconstructed
  sequences. Each header includes the sample/read-pair ID, transcript ID, and
  transcript interval, and resolved or ambiguous viral-adaptor status.
* ``concordance_<sample>.csv``: one decision per input read pair, including
  accepted transcript, interval, and adaptor status or a discard reason. Reasons distinguish
  an unmatched mate, mates with no shared transcript, and a shared transcript
  with incompatible orientation/order.

The interval is reported as 1-based, inclusive coordinates, suitable for the
downstream UTR-trimming stage. Input R1 FASTA headers must carry the
``junction_probe`` field produced by the updated paired trimmer and preserved
by BSA filtering. Existing BSA-filtered files without this field must be
regenerated from paired trimming onward. Internally, BLAST's 1-based inclusive subject
coordinates are converted to 0-based, half-open Python slice coordinates.

Stage B preserves ambiguous records and Stage C translates them; neither
resolves their junction. Interpret such translated sequences with caution.
The later nucleotide-consensus script rejects ambiguous adaptor status during
its own classification. A reference-derived reconstruction is a model of the
selected transcript interval, not an independently observed full insert.
BLAST target/HSP limits, repeat matches, the single-best-hit selection, and
the required library orientation can affect which pairs are retained.

The transcriptome, one sample's pairs, unique sequences, and parsed hits are
held in memory. Sample FASTA and CSV outputs are written directly to final
paths and can be partial if processing fails; existing files are overwritten.
The reference database is rebuilt on every run.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import tempfile
from collections import namedtuple
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# Resolve the repository root from this script, not the shell's current
# directory. The script lives at ROOT/STEPTHREE/<run>/A_CONCORDANT_PAIRS/, so
# parents[3] is ROOT. This keeps defaults stable under terminal and SLURM runs.
PROJECT_ROOT = Path(__file__).resolve().parents[3]
# Stage B of STEPTWO produces paired, gzip-compressed FASTA files here.
INPUT_DIR = PROJECT_ROOT / "STEPTWO/TOPP2_BSA/B_RESULTS_FROM_BSA_FILTERING_USING_R1_AND_R2_TOPP2_BSA"
# Stage A's accepted cDNA sequences and per-pair diagnostic reports go here.
OUTPUT_DIR = Path(__file__).resolve().parent / "RESULTS"
# Reference FASTA and database artifacts are kept together in the existing
# Arabidopsis transcriptome folder.
TRANSCRIPTOME_DIR = PROJECT_ROOT / "STEPTHREE/Arabidopsis_transcriptome"
TRANSCRIPTOME_PATH = (
    TRANSCRIPTOME_DIR
    / "Araport11_cdna_20240409.gz"
)

# This sequence was recovered from the earlier STEPTHREE translation attempt.
# Its final C is intentional: it preserves the viral/transcript frame junction.
VIRUS_TRANSLATION_START = "ATGCTCGGGGATCCGAATTC"
FORWARD_ADAPTOR = "AAGC"
MIN_JUNCTION_PROBE_LENGTH = 16
MIN_JUNCTION_ALIGNMENT_LENGTH = 12
MAX_JUNCTION_ERROR_RATE = 0.10
MIN_JUNCTION_ERROR_RATE_MARGIN = 0.05
# These are the BLAST tabular output columns, in the same order used below.
# q = query read; s = subject transcript; coordinates are reported by BLAST
# as 1-based inclusive values.
OUTFMT_FIELDS = (
    "qseqid sseqid pident qlen qstart qend sstart send sstrand bitscore"
)


# Named tuples make each alignment/pair's fields readable without needing a
# custom class. BlastHit coordinates are stored as 0-based, half-open values.
BlastHit = namedtuple(
    "BlastHit",
    "transcript_id identity query_coverage subject_start subject_end strand bitscore",
)
ReadPair = namedtuple("ReadPair", "pair_id r1 r2 junction_probe")


def open_text(path):
    """Open a FASTA path as a text stream, supporting plain and gzip files.

    Compression is selected by the ``.gz`` suffix; the contents are not
    inspected to infer a compression format.
    """
    path = Path(path)
    if path.suffix == ".gz":
        # SeqIO parses text, so gzip must decode bytes as text while reading.
        return gzip.open(path, "rt")
    return path.open()


def read_transcriptome(path):
    """Return all reference records as ``{transcript_id: sequence}``.

    The full reference is retained in memory because reconstruction later
    needs random access to the transcript sequence for each accepted pair.
    Biopython's ``record.id`` is the first whitespace-delimited FASTA header
    token; this is also the identifier BLAST returns for the subject.
    """
    transcripts = {}
    with open_text(path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            # A transcript ID must point to exactly one sequence. Otherwise a
            # BLAST subject ID could not be resolved unambiguously.
            if record.id in transcripts:
                raise ValueError(f"Duplicate transcript ID in {path}: {record.id}")
            sequence = str(record.seq).upper()
            if not sequence:
                raise ValueError(f"Empty transcript sequence in {path}: {record.id}")
            transcripts[record.id] = sequence
    if not transcripts:
        raise ValueError(f"No FASTA transcript records found in {path}")
    return transcripts


def load_read_pairs(r1_path, r2_path):
    """Load corresponding R1/R2 records, rejecting desynchronized FASTAs.

    Records are assumed to appear in matching order. Both their IDs and total
    counts are checked to verify that assumption. Sequences are retained in
    memory for the sample's BLAST searches and pair-level decisions.
    """
    pairs = []
    with open_text(r1_path) as r1_handle, open_text(r2_path) as r2_handle:
        r1_records = SeqIO.parse(r1_handle, "fasta")
        r2_records = SeqIO.parse(r2_handle, "fasta")
        # A unique sentinel distinguishes an exhausted iterator from a record.
        # Lockstep reads reveal the exact point where one mate file is shorter.
        sentinel = object()
        while True:
            r1 = next(r1_records, sentinel)
            r2 = next(r2_records, sentinel)
            if r1 is sentinel or r2 is sentinel:
                if r1 is not sentinel or r2 is not sentinel:
                    # A missing mate would make all subsequent pairings wrong.
                    raise ValueError(f"R1/R2 FASTA files have different record counts: {r1_path}, {r2_path}")
                break
            if r1.id != r2.id:
                # The same generated ID must refer to the same original pair.
                raise ValueError(
                    f"R1/R2 IDs differ for pair {len(pairs) + 1}: {r1.id!r} vs {r2.id!r}"
                )
            metadata = dict(
                field.split("=", 1)
                for field in r1.description.split()[1:]
                if "=" in field
            )
            junction_probe = metadata.get("junction_probe")
            if junction_probe is None:
                raise ValueError(
                    f"Missing junction_probe metadata for pair {r1.id} in {r1_path}"
                )
            # Normalize case once so BLAST results and reference comparisons
            # use a consistent DNA alphabet.
            pairs.append(
                ReadPair(
                    r1.id,
                    str(r1.seq).upper(),
                    str(r2.seq).upper(),
                    junction_probe.upper(),
                )
            )
    return pairs


def parse_blast_output(path, minimum_identity, minimum_query_coverage):
    """Parse BLAST tabular output and keep hits meeting both thresholds.

    Each surviving item records the subject transcript, alignment strand,
    identity, query coverage, subject interval, and bit score. Query coverage
    is the percentage of the full read spanned by qstart..qend.
    """
    hits_by_query = {}
    with open(path) as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) != 10:
                raise ValueError(f"Unexpected BLAST output row with {len(row)} columns: {row!r}")
            # Column order is defined by OUTFMT_FIELDS above.
            query_id, transcript_id = row[:2]
            identity = float(row[2])
            query_length = int(row[3])
            query_start, query_end = int(row[4]), int(row[5])
            subject_start, subject_end = int(row[6]), int(row[7])
            strand = row[8]
            bitscore = float(row[9])
            # BLAST coordinates include both endpoints. abs() also handles
            # query coordinates reported in descending order.
            query_coverage = 100.0 * (abs(query_end - query_start) + 1) / query_length
            # Reject a hit if either independent alignment-quality threshold
            # fails; only the remaining hits are considered for read pairing.
            if identity < minimum_identity or query_coverage < minimum_query_coverage:
                continue
            hit = BlastHit(
                transcript_id=transcript_id,
                identity=identity,
                query_coverage=query_coverage,
                # Convert BLAST's 1-based inclusive subject coordinates to a
                # Python slice: start is decremented; end stays exclusive.
                subject_start=min(subject_start, subject_end) - 1,
                subject_end=max(subject_start, subject_end),
                strand=strand,
                bitscore=bitscore,
            )
            hits_by_query.setdefault(query_id, []).append(hit)
    return hits_by_query


def best_hit_by_transcript(hits):
    """Keep the strongest alignment per transcript and alignment strand.

    A read can hit multiple transcripts or multiple locations on one
    transcript. This function deliberately collapses all locations for a
    transcript/strand to one representative hit: highest bit score, then
    query coverage, then identity. A weaker alternate location on the same
    transcript/strand is not considered later in pair selection.
    """
    best = {}
    for hit in hits:
        key = (hit.transcript_id, hit.strand)
        # Tuple comparison applies the ranking priority from left to right.
        rank = (hit.bitscore, hit.query_coverage, hit.identity)
        previous = best.get(key)
        if previous is None or rank > (
            previous.bitscore,
            previous.query_coverage,
            previous.identity,
        ):
            best[key] = hit
    return best


def _edit_distance(first, second):
    """Return Levenshtein distance for the short junction probes."""
    previous = list(range(len(second) + 1))
    for row_index, first_base in enumerate(first, 1):
        current = [row_index]
        for column_index, second_base in enumerate(second, 1):
            current.append(
                min(
                    current[-1] + 1,
                    previous[column_index] + 1,
                    previous[column_index - 1]
                    + (first_base != second_base),
                )
            )
        previous = current
    return previous[-1]


def _probe_error_rate(probe, transcript, transcript_start):
    """Compare available probe/reference bases with normalized edit distance.

    The comparison is truncated at the transcript end; fewer than 12
    available bases makes this hypothesis unavailable rather than a mismatch.
    """
    if transcript_start < 0:
        return None
    compared_length = min(len(probe), len(transcript) - transcript_start)
    if compared_length < MIN_JUNCTION_ALIGNMENT_LENGTH:
        return None
    expected = transcript[transcript_start:transcript_start + compared_length]
    return _edit_distance(probe[:compared_length], expected) / compared_length


def classify_adaptor_junction(junction_probe, transcript, r1_subject_start):
    """Classify a candidate adaptor using two transcript-alignment hypotheses.

    A ``none`` probe is treated as absent without a comparison. For other
    probes, at least 16 probe bases and 12 compared bases are required. One
    hypothesis must have at most 10% edit error and beat the other by at least
    5 percentage points if both can be evaluated; otherwise the result is
    ambiguous.
    """
    if junction_probe.lower() == "none":
        return "absent", 0
    if (
        len(junction_probe) < MIN_JUNCTION_PROBE_LENGTH
        or junction_probe[:len(FORWARD_ADAPTOR)] != FORWARD_ADAPTOR
    ):
        return "ambiguous", -4 if r1_subject_start >= 4 else 0

    # Present: the transcript begins after the four candidate adaptor bases.
    # Absent: those four bases belong to the transcript immediately upstream
    # of the trimmed R1 alignment and should be restored to the interval.
    adaptor_rate = _probe_error_rate(
        junction_probe[4:], transcript, r1_subject_start
    )
    native_rate = _probe_error_rate(
        junction_probe, transcript, r1_subject_start - 4
    )
    if adaptor_rate is not None and adaptor_rate <= MAX_JUNCTION_ERROR_RATE and (
        native_rate is None
        or native_rate - adaptor_rate >= MIN_JUNCTION_ERROR_RATE_MARGIN
    ):
        return "present", 0
    if native_rate is not None and native_rate <= MAX_JUNCTION_ERROR_RATE and (
        adaptor_rate is None
        or adaptor_rate - native_rate >= MIN_JUNCTION_ERROR_RATE_MARGIN
    ):
        return "absent", -4
    return "ambiguous", -4 if r1_subject_start >= 4 else 0


def find_concordant_transcript(
    r1_hits, r2_hits, transcripts, junction_probe="none"
):
    """Find a same-transcript paired hit and rebuild its transcript interval.

    Expected geometry for this library is R1 on the transcript plus strand,
    followed downstream by R2 on the minus strand. A compatible pair must use
    the same transcript and have R1's subject start no later than R2's subject
    start. Overlapping alignments are allowed. The reference slice from the
    earlier start through the later end fills any gap and resolves overlap
    without duplicating bases.

    Returns ``(sequence, transcript_id, interval, adaptor_status)`` on success,
    otherwise ``(None, "", reason, "")``. The interval is returned as a
    1-based inclusive string for use in downstream FASTA metadata.
    """
    r1_by_transcript = best_hit_by_transcript(r1_hits)
    r2_by_transcript = best_hit_by_transcript(r2_hits)
    candidates = []
    junction_has_adaptor_candidate = junction_probe.lower() != "none"
    for (transcript_id, r1_strand), r1_hit in r1_by_transcript.items():
        # Pairing is deliberately transcript-specific: an R2 hit elsewhere
        # cannot make an R1 hit on this transcript concordant.
        r2_hit = r2_by_transcript.get((transcript_id, "minus"))
        if r1_strand != "plus" or r2_hit is None:
            continue
        # This is an ordering rule, not a minimum-distance or non-overlap rule.
        # A provisional shift allows a native four-base junction to be
        # restored before enforcing the final pair order below.
        start_tolerance = 4 if junction_has_adaptor_candidate else 0
        if r1_hit.subject_start > r2_hit.subject_start + start_tolerance:
            continue
        # Add both alignment scores to rank alternative compatible transcripts.
        candidates.append((r1_hit.bitscore + r2_hit.bitscore, r1_hit, r2_hit))

    if not candidates:
        # Distinguish a missing alignment from two alignments on different
        # transcripts and from shared-transcript hits with wrong geometry.
        if not r1_hits or not r2_hits:
            return None, "", "unmatched_mate", ""
        if not set(hit.transcript_id for hit in r1_hits).intersection(
            hit.transcript_id for hit in r2_hits
        ):
            return None, "", "different_transcripts", ""
        return None, "", "incompatible_orientation_or_order", ""

    # Rank alternative compatible transcripts by combined bit score; break
    # ties using combined identity and then combined query coverage.
    # Junction classification happens only after this ranking, so it cannot
    # influence which transcript wins among the candidate alignments.
    _, r1_hit, r2_hit = max(
        candidates,
        key=lambda candidate: (
            candidate[0],
            candidate[1].identity + candidate[2].identity,
            candidate[1].query_coverage + candidate[2].query_coverage,
        ),
    )
    transcript_id = r1_hit.transcript_id
    adaptor_status, r1_start_adjustment = classify_adaptor_junction(
        junction_probe, transcripts[transcript_id], r1_hit.subject_start
    )
    corrected_r1_start = r1_hit.subject_start + r1_start_adjustment
    # The provisional tolerance above is not sufficient on its own: require
    # valid ordering after the selected junction adjustment has been applied.
    if corrected_r1_start > r2_hit.subject_start:
        return None, "", "incompatible_orientation_or_order", adaptor_status
    # Restore four upstream reference bases for a native candidate, or
    # provisionally for an ambiguous candidate when the coordinates allow it.
    start = min(
        corrected_r1_start,
        r2_hit.subject_start,
    )
    end = max(r1_hit.subject_end, r2_hit.subject_end)
    # Use the annotated transcript sequence as the source of the reconstructed
    # cDNA, rather than concatenating overlapping reads or their sequencing
    # errors. The viral leader already supplies the shared EcoRI junction site.
    # B_REMOVE_3UTR will later cut this interval at its stop boundary.
    adaptor_sequence = "AAGC" if adaptor_status == "present" else ""
    reconstructed = (
        VIRUS_TRANSLATION_START
        + adaptor_sequence
        + transcripts[transcript_id][start:end]
    )
    # Convert the Python interval back to 1-based inclusive coordinates for
    # the FASTA description and downstream annotation stages.
    return (
        reconstructed,
        transcript_id,
        f"{start + 1}-{end}",
        adaptor_status,
    )


def build_blast_database(transcriptome_path, transcript_db):
    """Build a nucleotide BLAST database from the supplied cDNA FASTA.

    The caller chooses the database prefix. For a gzip reference, only a
    temporary input copy is decompressed; the original reference is unchanged.
    """
    # The SLURM wrapper loads BLAST+ before invoking this script. Direct users
    # must make sure makeblastdb is available on PATH as well.
    makeblastdb = shutil.which("makeblastdb")
    if not makeblastdb:
        raise RuntimeError("BLAST+ is required; install makeblastdb and ensure it is on PATH.")

    db_input_path = transcriptome_path
    with tempfile.TemporaryDirectory(prefix="concordant_db_") as temporary_dir:
        if transcriptome_path.suffix == ".gz":
            # makeblastdb expects a plain FASTA path. Keep the uncompressed
            # copy temporary rather than creating a second reference file.
            db_input_path = Path(temporary_dir) / "transcriptome.fasta"
            with open_text(transcriptome_path) as source, db_input_path.open("w") as target:
                shutil.copyfileobj(source, target)
        run_command(
            [
                makeblastdb,
                "-in",
                str(db_input_path),
                "-dbtype",
                "nucl",
                # Preserve FASTA sequence IDs so BLAST subject IDs match the
                # transcript IDs used in the Python dictionary.
                "-parse_seqids",
                "-out",
                str(transcript_db),
            ],
            "makeblastdb",
        )


def run_command(command, label):
    """Run an external command and report its diagnostics on failure.

    Capturing both streams lets callers receive the tool's stderr in the
    raised exception instead of silently ignoring a nonzero exit status.
    """
    result = subprocess.run(
        command,
        universal_newlines=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if result.returncode:
        raise RuntimeError(
            f"{label} failed (exit {result.returncode}):\n{result.stderr.strip()}"
        )


def run_blast(transcript_db, query_ids, output_path, blast_threads=1):
    """Search unique sample sequences and write BLAST tabular hits to a file.

    ``query_ids`` maps sequence strings to synthetic query IDs. The tabular
    output columns are defined by ``OUTFMT_FIELDS`` and parsed later by
    :func:`parse_blast_output`.
    """
    blastn = shutil.which("blastn")
    if not blastn:
        raise RuntimeError("BLAST+ is required; install blastn and ensure it is on PATH.")

    with tempfile.TemporaryDirectory(prefix="concordant_blast_") as temporary_dir:
        query_path = Path(temporary_dir) / "queries.fasta"
        with query_path.open("w") as handle:
            # query_ids maps nucleotide sequence -> a short unique q ID. The
            # same read sequence occurring in several pairs is queried once.
            SeqIO.write(
                (
                    SeqRecord(Seq(sequence), id=query_id, description="")
                    for sequence, query_id in query_ids.items()
                ),
                handle,
                "fasta",
            )
        run_command(
            [
                blastn,
                "-task",
                # Standard nucleotide search; BLAST searches both subject
                # strands, while the actual library orientation is checked
                # later when R1 and R2 hits are paired.
                "blastn",
                "-num_threads",
                str(blast_threads),
                "-query",
                str(query_path),
                "-db",
                str(transcript_db),
                "-dust",
                # Mask low-complexity regions such as long homopolymers.
                "yes",
                "-evalue",
                # BLAST's initial significance cutoff, applied before the
                # identity and query-coverage thresholds in the Python parser.
                "1e-10",
                "-max_target_seqs",
                # Retain alternatives so a mate-compatible transcript can be
                # found, but cap highly repetitive query results. Any targets
                # beyond this BLAST limit cannot be considered downstream.
                "1000",
                "-max_hsps",
                # Limit each query/subject pair to one high-scoring segment.
                "1",
                "-outfmt",
                f"6 {OUTFMT_FIELDS}",
                "-out",
                str(output_path),
            ],
            "blastn",
        )


def process_sample(
    r1_path,
    r2_path,
    transcript_db,
    transcripts,
    output_dir,
    minimum_identity,
    minimum_query_coverage,
    blast_threads=1,
):
    """Process one sample and return counts and its two output paths.

    R1/R2 records are validated first. Distinct sequences are searched once;
    their hits are then mapped back to each original read pair to write one
    accepted/discarded decision per pair.
    """
    pairs = load_read_pairs(r1_path, r2_path)
    query_ids = {}
    for pair in pairs:
        for sequence in (pair.r1, pair.r2):
            if sequence not in query_ids:
                # Short synthetic IDs avoid spaces or unusual input characters
                # in FASTA headers passed to BLAST.
                query_ids[sequence] = f"q{len(query_ids):09d}"

    # Derive a stable sample label from the B-stage filename.
    sample_name = r1_path.name
    if sample_name.startswith("UNIQUE_filtered_"):
        sample_name = sample_name[len("UNIQUE_filtered_"):]
    for suffix in ("_R1_trim.fasta.gz", "_R1_trim.fasta"):
        if sample_name.endswith(suffix):
            sample_name = sample_name[:-len(suffix)]
            break
    output_path = output_dir / f"concordant_{sample_name}.fasta.gz"
    report_path = output_dir / f"concordance_{sample_name}.csv"

    # BLAST output can be large. Keep the query FASTA and raw hit table
    # temporary, retaining only parsed hits needed for pair-level decisions.
    # BLAST's target and HSP limits apply before the Python thresholds.
    with tempfile.TemporaryDirectory(prefix=f"{sample_name}_") as temporary_dir:
        blast_path = Path(temporary_dir) / "hits.tsv"
        run_blast(transcript_db, query_ids, blast_path, blast_threads)
        hits_by_query_id = parse_blast_output(
            blast_path, minimum_identity, minimum_query_coverage
        )

    # Map synthetic BLAST query IDs back to sequence keys. This lets each
    # original pair retrieve its R1 and R2 hit lists directly by sequence.
    hits_by_sequence = {
        sequence: hits_by_query_id.get(query_id, [])
        for sequence, query_id in query_ids.items()
    }
    accepted = 0
    # The report has one row per input pair. Only concordant pairs go to FASTA;
    # every discarded pair and its reason remain auditable in the CSV.
    with gzip.open(output_path, "wt") as fasta_out, report_path.open("w", newline="") as report_out:
        report = csv.writer(report_out)
        report.writerow(
            [
                "Pair_ID",
                "Status",
                "Transcript_ID",
                "Transcript_interval",
                "Viral_Adaptor_Status",
                "Reason",
            ]
        )
        for pair in pairs:
            sequence, transcript_id, detail, adaptor_status = find_concordant_transcript(
                hits_by_sequence[pair.r1],
                hits_by_sequence[pair.r2],
                transcripts,
                pair.junction_probe,
            )
            if sequence is None:
                # A nonempty reason explains why this pair was not emitted.
                report.writerow(
                    [
                        pair.pair_id,
                        "discarded",
                        "",
                        "",
                        adaptor_status,
                        detail,
                    ]
                )
                continue
            accepted += 1
            record_id = f"{sample_name}__{pair.pair_id}"
            # Include the 1-based inclusive interval and transcript ID used by
            # B_REMOVE_3UTR to locate this sequence in the same cDNA reference.
            SeqIO.write(
                SeqRecord(
                    Seq(sequence),
                    id=record_id,
                    description=(
                        f"transcript={transcript_id} interval={detail} "
                        f"viral_adaptor={adaptor_status}"
                    ),
                ),
                fasta_out,
                "fasta",
            )
            report.writerow(
                [
                    pair.pair_id,
                    "concordant",
                    transcript_id,
                    detail,
                    adaptor_status,
                    "",
                ]
            )

    return len(pairs), accepted, output_path, report_path


def main():
    """Parse options, prepare the reference database, and process all samples.

    Input, output, and reference paths can be overridden independently. The
    default values connect this script to its expected repository layout.
    Processing stops on the first invalid input or external-tool failure.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    # Defaults connect this stage to STEPTWO B and the repository's cDNA folder.
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--transcriptome", type=Path, default=TRANSCRIPTOME_PATH)
    parser.add_argument("--minimum-identity", type=float, default=90.0)
    parser.add_argument("--minimum-query-coverage", type=float, default=80.0)
    parser.add_argument("--blast-threads", type=int, default=1)
    args = parser.parse_args()

    # Identity and coverage are percentages. Validate before file parsing or
    # external commands so invalid settings fail early and clearly.
    if not 0 <= args.minimum_identity <= 100:
        parser.error("--minimum-identity must be between 0 and 100")
    if not 0 <= args.minimum_query_coverage <= 100:
        parser.error("--minimum-query-coverage must be between 0 and 100")
    if args.blast_threads < 1:
        parser.error("--blast-threads must be at least 1")

    if not args.transcriptome.is_file():
        raise FileNotFoundError(
            f"Transcript FASTA not found: {args.transcriptome}. "
            "Set --transcriptome to an existing FASTA file."
        )
    # Keep reference sequences in memory so BLAST subject IDs can be resolved
    # to the exact reference bases used for reconstruction.
    transcripts = read_transcriptome(args.transcriptome)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    # Build the database once per invocation and reuse it for every sample.
    # The prefix is adjacent to the reference, so that directory must be
    # writable; makeblastdb rebuilds database files at this prefix.
    transcript_db = args.transcriptome.with_suffix("")
    transcript_db = transcript_db.with_name(f"{transcript_db.name}_blastdb")
    build_blast_database(args.transcriptome, transcript_db)

    # Discover samples from R1 names, derive each R2 path, and fail explicitly
    # for a missing mate rather than processing an incomplete sample set.
    r1_files = sorted(args.input_dir.glob("UNIQUE_filtered_*_R1_trim.fasta*"))
    if not r1_files:
        raise FileNotFoundError(f"No filtered R1 FASTA files found in {args.input_dir}")
    for r1_path in r1_files:
        r2_name = r1_path.name.replace("_R1_trim.fasta", "_R2_trim.fasta")
        r2_path = r1_path.with_name(r2_name)
        if not r2_path.exists():
            raise FileNotFoundError(f"Missing R2 mate for {r1_path}: {r2_path}")
        # Process samples sequentially. They share the loaded reference and
        # BLAST database but receive independent FASTA and CSV outputs.
        total, accepted, output_path, report_path = process_sample(
            r1_path,
            r2_path,
            transcript_db,
            transcripts,
            args.output_dir,
            args.minimum_identity,
            args.minimum_query_coverage,
            args.blast_threads,
        )
        print(
            f"{r1_path.name}: retained {accepted:,}/{total:,} pairs; "
            f"FASTA={output_path}; report={report_path}",
            flush=True,
        )


if __name__ == "__main__":
    main()

"""
Job ID: 39627273
Compute host: rome060
Started: Wed Dec 16 07:55:55 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
Biopython: 1.77
UNIQUE_filtered_AAA_TOPP2_SL2_r1_R1_trim.fasta.gz: retained 10,881/78,977 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_AAA_TOPP2_SL2_r1.csv
UNIQUE_filtered_AAG_TOPP2_SL2_r2_R1_trim.fasta.gz: retained 15,562/127,432 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_AAG_TOPP2_SL2_r2.csv
UNIQUE_filtered_ACA_TOPP2_SL2_r3_R1_trim.fasta.gz: retained 13,098/92,071 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_ACA_TOPP2_SL2_r3.csv
UNIQUE_filtered_CCA_TOPP2_SL1_r1_R1_trim.fasta.gz: retained 7,423/43,542 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CCA_TOPP2_SL1_r1.csv
UNIQUE_filtered_CGA_TOPP2_SL1_r3_R1_trim.fasta.gz: retained 1,109/20,117 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CGA_TOPP2_SL1_r3.csv
UNIQUE_filtered_CGC_TOPP2_SL1_r2_R1_trim.fasta.gz: retained 11,739/55,317 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CGC_TOPP2_SL1_r2.csv
Completed: Wed Dec 16 08:01:30 EST 2026

Job ID: 39582904
Compute host: rome005
Started: Sat Dec 12 15:24:42 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
Biopython: 1.77
UNIQUE_filtered_AAA_TOPP2_SL2_r1_R1_trim.fasta.gz: retained 13,474/76,443 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_AAA_TOPP2_SL2_r1.csv
UNIQUE_filtered_AAG_TOPP2_SL2_r2_R1_trim.fasta.gz: retained 16,638/115,780 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_AAG_TOPP2_SL2_r2.csv
UNIQUE_filtered_ACA_TOPP2_SL2_r3_R1_trim.fasta.gz: retained 14,206/85,399 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_ACA_TOPP2_SL2_r3.csv
UNIQUE_filtered_CCA_TOPP2_SL1_r1_R1_trim.fasta.gz: retained 7,483/42,789 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CCA_TOPP2_SL1_r1.csv
UNIQUE_filtered_CGA_TOPP2_SL1_r3_R1_trim.fasta.gz: retained 1,131/19,283 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CGA_TOPP2_SL1_r3.csv
UNIQUE_filtered_CGC_TOPP2_SL1_r2_R1_trim.fasta.gz: retained 11,838/54,031 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CGC_TOPP2_SL1_r2.csv
Completed: Sat Dec 12 15:29:47 EST 2026



Job ID: 39579392
Compute host: rome039
Started: Fri Dec 11 09:15:51 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
Biopython: 1.77
UNIQUE_filtered_AAA_TOPP2_SL2_r1_R1_trim.fasta.gz: retained 13,390/76,443 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_AAA_TOPP2_SL2_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_AAA_TOPP2_SL2_r1.csv
UNIQUE_filtered_AAG_TOPP2_SL2_r2_R1_trim.fasta.gz: retained 16,598/115,780 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_AAG_TOPP2_SL2_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_AAG_TOPP2_SL2_r2.csv
UNIQUE_filtered_ACA_TOPP2_SL2_r3_R1_trim.fasta.gz: retained 14,191/85,399 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_ACA_TOPP2_SL2_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_ACA_TOPP2_SL2_r3.csv
UNIQUE_filtered_CCA_TOPP2_SL1_r1_R1_trim.fasta.gz: retained 7,480/42,789 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CCA_TOPP2_SL1_r1.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CCA_TOPP2_SL1_r1.csv
UNIQUE_filtered_CGA_TOPP2_SL1_r3_R1_trim.fasta.gz: retained 1,130/19,283 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CGA_TOPP2_SL1_r3.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CGA_TOPP2_SL1_r3.csv
UNIQUE_filtered_CGC_TOPP2_SL1_r2_R1_trim.fasta.gz: retained 11,831/54,031 pairs; FASTA=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordant_CGC_TOPP2_SL1_r2.fasta.gz; report=/scratch/adownie/TOPP2/STEPTHREE/TOPP2_12092026/A_CONCORDANT_PAIRS/RESULTS/concordance_CGC_TOPP2_SL1_r2.csv
Completed: Fri Dec 11 09:20:09 EST 2026
"""