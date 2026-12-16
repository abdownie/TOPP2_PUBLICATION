#!/usr/bin/env python3
"""Find STEPTHREE nucleotide fragments that align to Araport11 cDNA transcripts.

Place in the pipeline
---------------------
This script is the nucleotide-level STEPFOUR search. It reads gzip-compressed
nucleotide FASTAs produced by STEPTHREE/B_REMOVE_3UTR and searches each
sample against an Araport11 cDNA transcriptome with NCBI BLASTN. It uses cDNA,
not CDS or protein, as the reference: cDNAs retain untranslated regions, and
distinct transcripts can encode identical proteins while differing in their
nucleotide sequence. A subject ID in the BLAST reports therefore identifies
a cDNA transcript model. A match is sequence evidence, not by itself evidence
that a query encodes a functional or biologically relevant protein.

What happens to each query
--------------------------
1. Select files named ``trimmed_3utr_concordant_*.fasta.gz`` from the input
   directory. Each FASTA record is one query. FASTA IDs (the first word in
   each header) must be unique within a file because they join input records
   to BLAST's ``qseqid`` values.
2. Decompress each sample to a temporary FASTA and run local nucleotide
   alignment (``blastn -task blastn``). Query sequences, including any viral
   leader, are not trimmed further; local alignment allows a matching
   subregion to align without the entire query matching.
3. Classify each original record as matched if BLASTN reports at least one
   alignment under the selected settings, otherwise unmatched. The matched
   and unmatched FASTAs contain the complete original records, not just
   aligned subsequences.
4. Write every alignment BLASTN reported to a tab-separated hit table and
   select one representative alignment for each matched query in a CSV
   summary.
5. Process sample files concurrently and print per-file and aggregate counts.

The script does not translate queries, assess coding frame, establish unique
transcript-isoform identity, or apply a cross-sample recurrence threshold.
A query can align to multiple transcript IDs; inspect its full hit table
when evaluating isoform ambiguity. The later consensus stage must apply the
chosen occurrence rule to these transcript-level results.

Inputs and outputs
------------------
By default, queries come from
``STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS`` and the reference is
``STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz``. These
defaults are resolved relative to this script's location. The prebuilt
nucleotide database is read from this script's ``BLASTn_data_base`` directory.
If the expected database index files are absent or incomplete, the script
builds the database there from the selected cDNA FASTA.

For each ``trimmed_3utr_concordant_*.fasta.gz`` input, the output directory
receives:

* ``matched_...fasta.gz`` and ``unmatched_...fasta.gz``: complete original
  nucleotide records partitioned by whether BLASTN reported at least one hit.
* ``blastn_hits_...tsv``: a header row followed by all alignments BLASTN
  reported. Columns, in order, are query ID (``qseqid``), transcript ID
  (``sseqid``), percent identity, alignment length, query and subject lengths,
  query and subject start/end coordinates, subject strand, E-value, bit score,
  and query coverage for the high-scoring segment pair (HSP).
* ``blastn_summary_...csv``: one row per query record. Matched queries have
  the best alignment's values; unmatched queries have ``unmatched`` status
  and blank alignment fields. The representative hit is the one with the
  highest bit score, with lower E-value used to break a tie. Its columns are
  ``Query_ID``, ``Status``, ``Best_Subject_ID``, ``Percent_Identity``,
  ``Alignment_Length``, ``Query_Length``, ``Query_Start``, ``Query_End``,
  ``Subject_Start``, ``Subject_End``, ``Subject_Strand``, ``Evalue``,
  ``Bit_Score``, and ``Query_Coverage_HSP``.

The TSV contains every alignment BLASTN reports, not necessarily every
possible transcript match: the E-value cutoff and maximum-target limit apply.
The default maximum is 1,000 transcript targets per query. In particular,
``matched`` only means that at least one reported alignment exists; this
script does not add a percent-identity, query-coverage, or biological
significance cutoff beyond the BLASTN settings.
BLASTN is run with its ``blastn`` task, DUST low-complexity filtering enabled,
and at most one high-scoring segment pair (HSP) per query/subject pair. Other
scoring and search options use BLASTN's defaults.

When rerun, output files with the same names are replaced. Each report is
written to a temporary file before its final output name is replaced.

Dependencies and running
------------------------
Requires Python 3, Biopython, and NCBI BLAST+ ``blastn``. ``makeblastdb`` is
also required only when the nucleotide database must be built or rebuilt.
All other imports are from the Python standard library. On the MCC, the
companion SLURM script loads BLAST+ module
``ncbi-rmblastn-2.11.0-gcc-9.3.0-httrwxx``.

Run ``python3 filter_araport11_hits.py --help`` for all command-line options.
For example, to use custom input, reference, database, and output locations:

``python3 filter_araport11_hits.py --input-dir /data/queries \\
  --transcriptome /data/Araport11_cdna.fasta.gz \\
  --database-dir /data/blastdb --output-dir /data/results``

The default E-value cutoff is ``1e-5``. Up to eight sample files are processed
concurrently by default, with one BLASTN thread per file; ``--workers`` sets
the number of concurrent files. ``--max-targets`` sets the maximum number of
subject transcripts BLASTN reports per query (default: 1,000).
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import tempfile
import unicodedata
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from Bio import SeqIO


# Resolve all project-relative defaults from this dated script's location.
# Keeping this version under STEPFOUR/11_21_2026 isolates its database and
# output files from the older protein-level STEPFOUR workflow.
SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
DEFAULT_QUERY_DIR = (
    PROJECT_ROOT / "STEPTHREE/TOPP2_12092026/B_REMOVE_3UTR/RESULTS"
)
DEFAULT_TRANSCRIPTOME = (
    PROJECT_ROOT / "STEPTHREE/Arabidopsis_transcriptome/"
    "Araport11_cdna_20240409.gz"
)
DEFAULT_OUTPUT_DIR = (
    SCRIPT_DIR / "BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER"
)
DEFAULT_DATABASE_DIR = SCRIPT_DIR / "BLASTn_data_base"
# The index basename must match the prefix passed to makeblastdb and BLASTN.
DATABASE_NAME = "Araport11_cdna_20240409_blastdb"
# These are the index files produced for a BLAST database in version-5 format.
BLAST_DB_V5_SUFFIXES = (
    ".ndb", ".nhr", ".nin", ".nog", ".nos", ".not", ".nsq", ".ntf", ".nto"
)
# BLAST's outfmt-6 column order. Keep this tuple synchronized with the
# ``-outfmt`` argument below because parsing relies on these exact positions.
BLAST_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qlen",
    "slen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "sstrand",
    "evalue",
    "bitscore",
    "qcovhsp",
)


def output_paths(input_path, output_dir):
    """Derive matched, unmatched, hit-table, and summary paths for a sample.

    The sample-specific input name is reused in every output name so results
    can be traced back to the originating TOPP2 data file.
    """
    suffix = ".fasta.gz"
    if not input_path.name.endswith(suffix):
        raise ValueError(
            "Expected a .fasta.gz query file: {}".format(input_path)
        )
    base = input_path.name[:-len(suffix)]
    return {
        "matched": output_dir / ("matched_" + base + ".fasta.gz"),
        "unmatched": output_dir / ("unmatched_" + base + ".fasta.gz"),
        "hits": output_dir / ("blastn_hits_" + base + ".tsv"),
        "summary": output_dir / ("blastn_summary_" + base + ".csv"),
    }


def open_text(path):
    """Open a FASTA as text, using gzip when the filename ends in ``.gz``."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(str(path), "rt")
    return path.open()


def parse_blast_output(path):
    """Parse BLAST's tab-separated rows and group alignments by query ID.

    Each query maps to a list because one nucleotide fragment can align to
    several transcript models. The complete lists are retained for the TSV;
    the summary later chooses only one representative alignment.
    """
    hits_by_query = {}
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            # BLAST outfmt 6 has no header, so validate the number of fields
            # before assigning names from BLAST_FIELDS.
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(BLAST_FIELDS):
                raise ValueError(
                    "Malformed BLAST output at {}:{} (expected {} columns)".format(
                        path, line_number, len(BLAST_FIELDS)
                    )
                )
            hit = dict(zip(BLAST_FIELDS, fields))
            hits_by_query.setdefault(hit["qseqid"], []).append(hit)
    return hits_by_query


def best_hit(hits):
    """Return the alignment with the highest bit score, then lowest E-value.

    The first alignment in ``hits`` is retained if both ranking values tie.
    """
    return max(
        hits,
        key=lambda hit: (float(hit["bitscore"]), -float(hit["evalue"])),
    )


def write_filtered_outputs(input_path, output_dir, hits_by_query, blast_rows):
    """Write all per-sample reports and partition the original query records.

    ``blast_rows`` contains every reported alignment; ``hits_by_query`` is
    used to classify each input record and select its best summary row.
    All reports are written to temporary siblings before any final output name
    is replaced; each individual replacement is a same-filesystem rename.
    """
    paths = output_paths(input_path, output_dir)
    # Stage output files alongside their final names so promotion by rename
    # stays on the same filesystem.
    temporary_paths = {
        key: path.with_name(path.name + ".tmp") for key, path in paths.items()
    }
    counts = {"matched": 0, "unmatched": 0}
    # A query ID is the join key between BLAST output and the original FASTA.
    # Duplicates would make that join ambiguous, so fail rather than guess.
    seen_ids = set()

    try:
        with open_text(input_path) as input_handle, \
             gzip.open(str(temporary_paths["matched"]), "wt") as matched_handle, \
             gzip.open(str(temporary_paths["unmatched"]), "wt") as unmatched_handle, \
             temporary_paths["hits"].open("w", newline="") as hits_handle, \
             temporary_paths["summary"].open("w", newline="") as summary_handle:
            # The TSV retains every alignment BLAST returned, including
            # alternative transcript models for the same query.
            hit_writer = csv.writer(hits_handle, delimiter="\t")
            hit_writer.writerow(BLAST_FIELDS)
            hit_writer.writerows(blast_rows)

            # The summary is intentionally narrower: one best alignment per
            # query, or a status row with blank hit fields when none matched.
            summary_writer = csv.writer(summary_handle)
            summary_writer.writerow(
                [
                    "Query_ID",
                    "Status",
                    "Best_Subject_ID",
                    "Percent_Identity",
                    "Alignment_Length",
                    "Query_Length",
                    "Query_Start",
                    "Query_End",
                    "Subject_Start",
                    "Subject_End",
                    "Subject_Strand",
                    "Evalue",
                    "Bit_Score",
                    "Query_Coverage_HSP",
                ]
            )

            for record in SeqIO.parse(input_handle, "fasta"):
                if record.id in seen_ids:
                    raise ValueError(
                        "Duplicate query ID {} in {}".format(
                            record.id, input_path
                        )
                    )
                seen_ids.add(record.id)
                query_hits = hits_by_query.get(record.id, [])
                if query_hits:
                    counts["matched"] += 1
                    # Preserve the full nucleotide sequence and description,
                    # not just the local region that BLAST aligned.
                    SeqIO.write(record, matched_handle, "fasta")
                    hit = best_hit(query_hits)
                    summary_writer.writerow(
                        [
                            record.id,
                            "matched",
                            hit["sseqid"],
                            hit["pident"],
                            hit["length"],
                            hit["qlen"],
                            hit["qstart"],
                            hit["qend"],
                            hit["sstart"],
                            hit["send"],
                            hit["sstrand"],
                            hit["evalue"],
                            hit["bitscore"],
                            hit["qcovhsp"],
                        ]
                    )
                else:
                    counts["unmatched"] += 1
                    SeqIO.write(record, unmatched_handle, "fasta")
                    summary_writer.writerow(
                        [record.id, "unmatched"] + [""] * 12
                    )

        # All files are complete at this point; replace their final names.
        promote_pairs = [
            (temporary_paths[key], paths[key])
            for key in ("matched", "unmatched", "hits", "summary")
        ]
        for temporary_path, final_path in promote_pairs:
            temporary_path.replace(final_path)
    except Exception:
        for temporary_path in temporary_paths.values():
            if temporary_path.exists():
                temporary_path.unlink()
        raise

    # Guard the partition invariant: every unique FASTA record has exactly
    # one classification.
    if counts["matched"] + counts["unmatched"] != len(seen_ids):
        raise RuntimeError("Internal error: not all FASTA records were classified")
    return counts


def prepare_query_fasta(input_path, output_path):
    """Decompress/copy one query FASTA to a BLAST-ready temporary file.

    FASTA IDs must be unique because BLAST uses the first header token as
    ``qseqid`` and later output writing joins results back to IDs.
    """
    seen_ids = set()
    record_count = 0
    with open_text(input_path) as input_handle, \
         output_path.open("w") as output_handle:
        for record in SeqIO.parse(input_handle, "fasta"):
            if record.id in seen_ids:
                raise ValueError(
                    "Duplicate query ID {} in {}".format(record.id, input_path)
                )
            seen_ids.add(record.id)
            record_count += 1
            SeqIO.write(record, output_handle, "fasta")
    if record_count == 0:
        raise ValueError("No FASTA records found in {}".format(input_path))
    return record_count


def process_query_file(
    input_path, output_dir, database_path, blastn, evalue, max_targets
):
    """Search one sample, then write its nucleotide outputs and reports.

    A private temporary directory holds the plain query FASTA and BLAST
    output. It is removed automatically after reports have been written.
    """
    final_paths = output_paths(input_path, output_dir)
    with tempfile.TemporaryDirectory(
        prefix="blastn_query_", dir=str(output_dir)
    ) as temporary_dir:
        temporary_dir = Path(temporary_dir)
        query_path = temporary_dir / "query.fasta"
        blast_path = temporary_dir / "blastn.tsv"
        prepare_query_fasta(input_path, query_path)

        # The standard blastn task performs local nucleotide alignments.
        # BLAST reports coordinates in both query and subject, so alignments
        # to different transcript isoforms can be inspected later.
        command = [
            blastn,
            "-task",
            "blastn",
            "-query",
            str(query_path),
            "-db",
            str(database_path),
            "-out",
            str(blast_path),
            "-outfmt",
            "6 " + " ".join(BLAST_FIELDS),
            # Significance threshold and result-size controls.
            "-evalue",
            str(evalue),
            "-max_target_seqs",
            str(max_targets),
            "-max_hsps",
            "1",
            # DUST masks low-complexity nucleotide regions; each worker uses
            # one BLAST thread because multiple files run concurrently below.
            "-dust",
            "yes",
            "-num_threads",
            "1",
        ]
        subprocess.run(command, check=True)
        # Parse every target alignment, preserving alternatives rather than
        # collapsing nucleotide evidence to a single protein-like match.
        hits_by_query = parse_blast_output(blast_path)
        rows = [
            [hit[field] for field in BLAST_FIELDS]
            for query_hits in hits_by_query.values()
            for hit in query_hits
        ]
        counts = write_filtered_outputs(
            input_path, output_dir, hits_by_query, rows
        )

    print(
        "{}: {:,} matched, {:,} unmatched; matched FASTA={}".format(
            input_path.name,
            counts["matched"],
            counts["unmatched"],
            final_paths["matched"],
        ),
        flush=True,
    )
    return counts


def database_is_built(database_path):
    """Return whether the expected BLAST nucleotide index appears complete.

    BLAST database version 5 uses the full set listed above. Older BLAST
    database formats use the core ``.nhr/.nin/.nsq`` files instead.
    """
    database_path = Path(database_path)
    v5_files = [
        database_path.with_name(database_path.name + suffix)
        for suffix in BLAST_DB_V5_SUFFIXES
    ]
    if database_path.with_name(database_path.name + ".ndb").exists():
        return all(path.is_file() for path in v5_files)
    return all(
        database_path.with_name(database_path.name + suffix).is_file()
        for suffix in (".nhr", ".nin", ".nsq")
    )


def build_database(transcriptome_path, database_path, makeblastdb):
    """Build a reusable nucleotide index from the compressed cDNA reference.

    The source is decompressed into a temporary FASTA, then makeblastdb writes
    index files into a temporary staging location. Only after the command
    succeeds are those index files moved to the persistent database path.
    """
    database_path = Path(database_path)
    database_path.parent.mkdir(parents=True, exist_ok=True)
    record_count = 0

    # Stage the potentially large intermediate FASTA and index files inside
    # the destination filesystem, so final file moves are atomic renames.
    with tempfile.TemporaryDirectory(
        prefix="building_araport11_blastdb_", dir=str(database_path.parent)
    ) as temporary_dir:
        temporary_dir = Path(temporary_dir)
        uncompressed_path = temporary_dir / "Araport11_cdna.fasta"
        temporary_database_path = temporary_dir / DATABASE_NAME
        with open_text(transcriptome_path) as source, \
             uncompressed_path.open("w") as destination:
            for record in SeqIO.parse(source, "fasta"):
                # Normalize descriptions for BLAST's database parser while
                # retaining the leading transcript sequence ID.
                record.description = unicodedata.normalize(
                    "NFKD", record.description
                ).encode("ascii", "ignore").decode("ascii")
                SeqIO.write(record, destination, "fasta")
                record_count += 1
        if record_count == 0:
            raise ValueError(
                "No nucleotide sequences found in {}".format(transcriptome_path)
            )

        # ``-parse_seqids`` preserves transcript identifiers as subject IDs.
        subprocess.run(
            [
                makeblastdb,
                "-in",
                str(uncompressed_path),
                "-dbtype",
                "nucl",
                "-parse_seqids",
                "-out",
                str(temporary_database_path),
            ],
            check=True,
        )
        generated_files = list(
            temporary_dir.glob(temporary_database_path.name + ".*")
        )
        if not generated_files:
            raise RuntimeError("makeblastdb produced no database index files")
        # Move the completed indexes under the requested persistent basename.
        for source_path in generated_files:
            suffix = source_path.name[len(temporary_database_path.name):]
            source_path.replace(
                database_path.with_name(database_path.name + suffix)
            )
    if not database_is_built(database_path):
        raise RuntimeError(
            "The nucleotide BLAST database is incomplete: {}".format(database_path)
        )
    print(
        "Built Arabidopsis nucleotide database from {:,} FASTA records.".format(
            record_count
        ),
        flush=True,
    )


def main():
    """Validate settings, prepare the database, and run sample searches."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    # Every path option can override the dated workflow's safe defaults.
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=DEFAULT_QUERY_DIR,
        help="Directory containing the compressed query FASTA files.",
    )
    parser.add_argument(
        "--transcriptome",
        type=Path,
        default=DEFAULT_TRANSCRIPTOME,
        help="Araport11 cDNA reference FASTA, optionally gzip-compressed.",
    )
    parser.add_argument(
        "--database-dir",
        type=Path,
        default=DEFAULT_DATABASE_DIR,
        help="Directory in which to read or build the nucleotide BLAST database.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory for matched FASTAs, hit tables, and summaries.",
    )
    parser.add_argument(
        "--evalue",
        type=float,
        default=1e-5,
        help="BLASTN E-value cutoff (default: 1e-5).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=8,
        help="Number of sample files to BLAST concurrently (default: 8).",
    )
    parser.add_argument(
        "--max-targets",
        type=int,
        default=1000,
        help=(
            "Maximum subject transcripts reported per query (default: 1000)."
        ),
    )
    args = parser.parse_args()

    # Reject invalid resource/search parameters before touching output files.
    if args.evalue <= 0:
        parser.error("--evalue must be greater than zero")
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    if args.max_targets < 1:
        parser.error("--max-targets must be at least 1")
    if not args.input_dir.is_dir():
        parser.error("Input directory does not exist: {}".format(args.input_dir))
    if not args.transcriptome.is_file():
        parser.error(
            "Transcriptome FASTA not found: {}".format(args.transcriptome)
        )

    # BLASTN is always needed; makeblastdb is needed only if no usable index
    # is already present in the selected database directory.
    blastn = shutil.which("blastn")
    makeblastdb = shutil.which("makeblastdb")
    if not blastn:
        parser.error("BLAST+ executable blastn must be available in PATH")

    database_path = args.database_dir / DATABASE_NAME
    if not database_is_built(database_path) and not makeblastdb:
        parser.error(
            "BLAST+ executable makeblastdb is required to build the "
            "nucleotide database"
        )

    # Only processed nucleotide records from STEPTHREE/B are query files;
    # protein FASTAs from the earlier workflow are deliberately not selected.
    input_files = sorted(
        args.input_dir.glob("trimmed_3utr_concordant_*.fasta.gz")
    )
    if not input_files:
        parser.error(
            "No trimmed_3utr_concordant_*.fasta.gz queries found in {}".format(
                args.input_dir
            )
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)

    print("BLASTN: {}".format(blastn))
    if makeblastdb:
        print("makeblastdb: {}".format(makeblastdb))
    print("E-value cutoff: {}".format(args.evalue))
    print("Query files: {}".format(len(input_files)))
    totals = {"matched": 0, "unmatched": 0}

    # Reuse the dated database when complete; otherwise build it from the
    # selected transcriptome FASTA.
    if database_is_built(database_path):
        print("Using nucleotide database: {}".format(database_path))
    else:
        args.database_dir.mkdir(parents=True, exist_ok=True)
        build_database(args.transcriptome, database_path, makeblastdb)

    # A worker handles one sample file, while each BLASTN process is limited
    # to one thread. This keeps total CPU use near --workers.
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [
            executor.submit(
                process_query_file,
                input_path,
                args.output_dir,
                database_path,
                blastn,
                args.evalue,
                args.max_targets,
            )
            for input_path in input_files
        ]
        for future in as_completed(futures):
            counts = future.result()
            totals["matched"] += counts["matched"]
            totals["unmatched"] += counts["unmatched"]

    print(
        "Completed: {:,} matched queries; {:,} unmatched queries.".format(
            totals["matched"], totals["unmatched"]
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()

    """
Job ID: 39627701
Compute host: rome037
Started: Wed Dec 16 08:47:40 EST 2026
Working directory: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026
/usr/bin/python3
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
Validated 6 nonempty nucleotide FASTA files.
Transcriptome: /scratch/adownie/TOPP2/STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz
BLAST database: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLASTn_data_base/Araport11_cdna_20240409_blastdb
BLASTN: /mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
makeblastdb: /mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
E-value cutoff: 1e-05
Query files: 6
Using nucleotide database: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLASTn_data_base/Araport11_cdna_20240409_blastdb
trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz: 1,109 matched, 0 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz
trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz: 7,404 matched, 19 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz
trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz: 10,674 matched, 207 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz
trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz: 12,740 matched, 358 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz
trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz: 11,727 matched, 12 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz
trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz: 15,122 matched, 440 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz
Completed: 58,776 matched queries; 1,036 unmatched queries.
Completed: Wed Dec 16 08:50:06 EST 2026


Job ID: 39582990
Compute host: rome087
Started: Sat Dec 12 15:36:07 EST 2026
Working directory: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026
/usr/bin/python3
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
Validated 6 nonempty nucleotide FASTA files.
Transcriptome: /scratch/adownie/TOPP2/STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz
BLAST database: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLASTn_data_base/Araport11_cdna_20240409_blastdb
BLASTN: /mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
makeblastdb: /mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
E-value cutoff: 1e-05
Query files: 6
Using nucleotide database: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLASTn_data_base/Araport11_cdna_20240409_blastdb
trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz: 1,129 matched, 2 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz
trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz: 7,464 matched, 19 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz
trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz: 13,896 matched, 310 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz
trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz: 13,256 matched, 218 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz
trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz: 11,826 matched, 12 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz
trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz: 16,201 matched, 437 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz
Completed: 63,772 matched queries; 998 unmatched queries.
Completed: Sat Dec 12 15:39:02 EST 2026



Job ID: 39579448
Compute host: rome001
Started: Fri Dec 11 10:21:09 EST 2026
Working directory: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026
/usr/bin/python3
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
/mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
Validated 6 nonempty nucleotide FASTA files.
Transcriptome: /scratch/adownie/TOPP2/STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz
BLAST database: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLASTn_data_base/Araport11_cdna_20240409_blastdb
BLASTN: /mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/blastn
makeblastdb: /mnt/gpfs3_amd/share/apps/spack/0.16.2-3602-af806a8c1e/opt/spack/linux-centos8-zen2/gcc-9.3.0/ncbi-rmblastn-2.11.0-httrwxxrxha4ptms5lqzpzovoq3lbzi2/bin/makeblastdb
E-value cutoff: 1e-05
Query files: 6
Using nucleotide database: /scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLASTn_data_base/Araport11_cdna_20240409_blastdb
trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz: 1,128 matched, 2 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CGA_TOPP2_SL1_r3.fasta.gz
trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz: 7,461 matched, 19 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CCA_TOPP2_SL1_r1.fasta.gz
trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz: 14,007 matched, 184 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_ACA_TOPP2_SL2_r3.fasta.gz
trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz: 13,180 matched, 210 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_AAA_TOPP2_SL2_r1.fasta.gz
trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz: 11,819 matched, 12 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_CGC_TOPP2_SL1_r2.fasta.gz
trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz: 16,277 matched, 321 unmatched; matched FASTA=/scratch/adownie/TOPP2/STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER/matched_trimmed_3utr_concordant_AAG_TOPP2_SL2_r2.fasta.gz
Completed: 63,872 matched queries; 748 unmatched queries.
Completed: Fri Dec 11 10:23:29 EST 2026
"""