#!/usr/bin/env python3
"""Filter STEPTHREE translated reads by local BLASTP similarity to Araport11.

The matched FASTAs retain each complete STEPTHREE query, including the viral
leader. BLASTP uses local alignments, so an unmatched leader does not need to
be removed before searching. TSV and CSV reports expose the matching regions
and query coverage for downstream review.

Requires Biopython, BLAST+ (blastp and makeblastdb), and a gzip-compressed
Araport11 protein FASTA.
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


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_QUERY_DIR = (
    PROJECT_ROOT / "STEPTHREE/NEW_TACK/C_TRANSLATE_HITS/RESULTS"
)
DEFAULT_PROTEOME = (
    PROJECT_ROOT / "STEPFOUR/BLASTp_data_base/Araport11_pep_20250411.gz"
)
DEFAULT_OUTPUT_DIR = (
    PROJECT_ROOT / "STEPFOUR/BLAST_RESULTS/ARAPORT11_TRANSLATION_FILTER"
)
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
    "evalue",
    "bitscore",
    "qcovhsp",
)


def output_paths(input_path, output_dir):
    """Return the four output files for one translated sample."""
    suffix = ".faa.gz"
    if not input_path.name.endswith(suffix):
        raise ValueError("Expected a .faa.gz query file: {}".format(input_path))
    base = input_path.name[:-len(suffix)]
    return {
        "matched": output_dir / ("matched_" + base + ".faa.gz"),
        "unmatched": output_dir / ("unmatched_" + base + ".faa.gz"),
        "hits": output_dir / ("blastp_hits_" + base + ".tsv"),
        "summary": output_dir / ("blastp_summary_" + base + ".csv"),
    }


def parse_blast_output(path):
    """Read BLAST tabular output, indexed by query ID."""
    hits_by_query = {}
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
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
    """Choose the top HSP by bit score, using E-value to break ties."""
    return max(
        hits,
        key=lambda hit: (float(hit["bitscore"]), -float(hit["evalue"])),
    )


def write_filtered_outputs(input_path, output_dir, hits_by_query, blast_rows):
    """Partition a query FASTA and write its hit and best-hit reports."""
    paths = output_paths(input_path, output_dir)
    temporary_paths = {
        key: path.with_name(path.name + ".tmp") for key, path in paths.items()
    }
    counts = {"matched": 0, "unmatched": 0}
    seen_ids = set()

    try:
        with gzip.open(str(input_path), "rt") as input_handle, \
             gzip.open(str(temporary_paths["matched"]), "wt") as matched_handle, \
             gzip.open(str(temporary_paths["unmatched"]), "wt") as unmatched_handle, \
             temporary_paths["hits"].open("w", newline="") as hits_handle, \
             temporary_paths["summary"].open("w", newline="") as summary_handle:
            hit_writer = csv.writer(hits_handle, delimiter="\t")
            hit_writer.writerow(BLAST_FIELDS)
            hit_writer.writerows(blast_rows)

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
                            hit["evalue"],
                            hit["bitscore"],
                            hit["qcovhsp"],
                        ]
                    )
                else:
                    counts["unmatched"] += 1
                    SeqIO.write(record, unmatched_handle, "fasta")
                    summary_writer.writerow([record.id, "unmatched"] + [""] * 11)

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

    if counts["matched"] + counts["unmatched"] != len(seen_ids):
        raise RuntimeError("Internal error: not all FASTA records were classified")
    return counts


def prepare_query_fasta(input_path, output_path):
    """Decompress a query FASTA for BLASTP and reject duplicate/empty IDs."""
    seen_ids = set()
    record_count = 0
    with gzip.open(str(input_path), "rt") as input_handle, \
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
    input_path, output_dir, database_path, blastp, evalue, max_targets
):
    """BLAST one sample, then write matched/unmatched FASTAs and reports."""
    final_paths = output_paths(input_path, output_dir)
    with tempfile.TemporaryDirectory(
        prefix="blastp_query_", dir=str(output_dir)
    ) as temporary_dir:
        temporary_dir = Path(temporary_dir)
        query_path = temporary_dir / "query.faa"
        blast_path = temporary_dir / "blastp.tsv"
        prepare_query_fasta(input_path, query_path)

        command = [
            blastp,
            "-query",
            str(query_path),
            "-db",
            str(database_path),
            "-out",
            str(blast_path),
            "-outfmt",
            "6 " + " ".join(BLAST_FIELDS),
            "-evalue",
            str(evalue),
            "-max_target_seqs",
            str(max_targets),
            "-max_hsps",
            "1",
            "-seg",
            "yes",
            "-num_threads",
            "1",
        ]
        subprocess.run(command, check=True)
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


def build_database(proteome_path, database_path, makeblastdb, temporary_dir):
    """Decompress the supplied protein FASTA and build a temporary BLAST DB."""
    uncompressed_path = Path(temporary_dir) / "Araport11_pep.faa"
    record_count = 0
    with gzip.open(str(proteome_path), "rt") as source, \
         uncompressed_path.open("w") as destination:
        for record in SeqIO.parse(source, "fasta"):
            record.description = unicodedata.normalize(
                "NFKD", record.description
            ).encode("ascii", "ignore").decode("ascii")
            SeqIO.write(record, destination, "fasta")
            record_count += 1
    if record_count == 0:
        raise ValueError("No protein FASTA records found in {}".format(proteome_path))

    subprocess.run(
        [
            makeblastdb,
            "-in",
            str(uncompressed_path),
            "-dbtype",
            "prot",
            "-parse_seqids",
            "-out",
            str(database_path),
        ],
        check=True,
    )
    print(
        "Built Arabidopsis protein database from {:,} FASTA records.".format(
            record_count
        ),
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_QUERY_DIR)
    parser.add_argument("--proteome", type=Path, default=DEFAULT_PROTEOME)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--evalue",
        type=float,
        default=1e-5,
        help="BLASTP E-value cutoff (default: 1e-5, as in the older script).",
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
        default=10,
        help="Maximum subject sequences reported per query (default: 10).",
    )
    args = parser.parse_args()

    if args.evalue <= 0:
        parser.error("--evalue must be greater than zero")
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    if args.max_targets < 1:
        parser.error("--max-targets must be at least 1")
    if not args.input_dir.is_dir():
        parser.error("Input directory does not exist: {}".format(args.input_dir))
    if not args.proteome.is_file():
        parser.error("Proteome FASTA not found: {}".format(args.proteome))

    blastp = shutil.which("blastp")
    makeblastdb = shutil.which("makeblastdb")
    if not blastp or not makeblastdb:
        parser.error(
            "BLAST+ executables blastp and makeblastdb must be available in PATH"
        )

    input_files = sorted(args.input_dir.glob("translated_*.faa.gz"))
    if not input_files:
        parser.error(
            "No translated_*.faa.gz queries found in {}".format(args.input_dir)
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    all_outputs = [
        path
        for input_path in input_files
        for path in output_paths(input_path, args.output_dir).values()
    ]
    existing = [str(path) for path in all_outputs if path.exists()]
    if existing:
        parser.error(
            "Refusing to overwrite existing results: {}".format(
                ", ".join(existing)
            )
        )

    print("BLASTP: {}".format(blastp))
    print("makeblastdb: {}".format(makeblastdb))
    print("E-value cutoff: {}".format(args.evalue))
    print("Query files: {}".format(len(input_files)))
    totals = {"matched": 0, "unmatched": 0}

    with tempfile.TemporaryDirectory(
        prefix="araport11_blastdb_", dir=str(args.output_dir)
    ) as temporary_dir:
        database_path = Path(temporary_dir) / "araport11_pep"
        build_database(args.proteome, database_path, makeblastdb, temporary_dir)
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            futures = [
                executor.submit(
                    process_query_file,
                    input_path,
                    args.output_dir,
                    database_path,
                    blastp,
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
