#!/usr/bin/env python3
"""
Classify TOPP2 nucleotide fusions and report client-protein fragment support.

Purpose and interpretation
--------------------------
This STEP FIVE script evaluates nucleotide fusions from STEP FOUR against
transcript and coding-sequence (CDS) references. Working in nucleotides lets
it compare the frame initiated at the viral ATG with the reference CDS frame
and check for a stop before entry into the CDS. It does not prove expression,
protein function, or direct physical interaction.

The fusion sequences were reconstructed from a selected reference transcript
in STEP THREE; gaps and bases in the reconstructed insert are not independent
read observations. STEP FOUR also searches these reference-derived sequences,
often against the same transcriptome. Therefore a BLAST match, an exact
reference match, or recurrence here is not independent validation of the
original read-level assignment. Review junction ambiguity and reference
provenance when interpreting the results.

Inputs and candidate selection
------------------------------
The program requires exactly six TOPP2 STEP FOUR BLASTn hit tables and their
corresponding matched nucleotide FASTAs, plus cDNA and CDS FASTAs and a GFF3
annotation. Defaults are derived from the project layout and can be overridden
with ``--blastn-dir``, ``--transcriptome``, ``--cds-fasta``, ``--gff``, and
``--output-dir``. Use mutually compatible references: transcript IDs and
coordinates must match the upstream reconstruction.

Only records in the matched FASTAs are considered. For each record, candidate
targets are the distinct BLAST subject IDs for that query plus the
``transcript`` ID in its FASTA header, if present; the latter is considered
even if not reported as a BLAST hit. BLAST alignment coordinates, scores, and
identity are not used in the subsequent decision. Each candidate is checked
against the same 1-based inclusive transcript interval from the query header.
Repeated BLAST rows for the same query/target are collapsed.

Frame and acceptance rules
--------------------------
1. Require explicit ``viral_adaptor=present``, ``absent``, or ``ambiguous``
   metadata. Missing or invalid status aborts the run. Ambiguous junctions are
   audited and their unchanged sequences are written to ``AMBIGUOUS_ADAPTOR``;
   they are neither frame-classified nor counted. Upstream ``none`` probes
   are classified as absent without a transcript comparison, while candidate
   probes may be resolved or marked ambiguous.
2. For resolved candidates, validate the fixed 20-nt viral leader and optional
   ``AAGC`` adaptor, and require the remaining insert to equal the candidate
   transcript at the header interval exactly. Locate that transcript's full
   CDS sequence exactly once in its cDNA; missing, absent, or repeated CDS
   matches cannot supply a usable CDS interval. GFF3 supplies labels, not the
   CDS coordinates used for this phase calculation.
3. If the insert overlaps the CDS, compare the phase at the overlap implied
   by translation from the viral ATG with the phase of the reference CDS.
   The sequence is never shifted to rescue an out-of-frame fusion. Candidates
   with a determinable frame are written to ``IN_FRAME`` or ``OUT_OF_FRAME``;
   these are frame classes, not final acceptance sets. An in-frame candidate
   can still fail a subsequent rule.
4. Reject out-of-frame candidates. For the remaining candidates, reject a
   stop in the viral translation frame before the CDS entry position. Extract
   the CDS-overlapping fragment and translate complete reference-frame codons
   up to the first stop. Partial leading codon bases are skipped only for
   peptide translation, not removed from the fusion or nucleotide fragment.
   Require at least six amino acids; a stop does not count.

Recurrence and outputs
----------------------
Accepted query/target assignments are grouped by gene and identical full CDS
sequence. Same-gene isoforms with identical CDS sequences share a client ID;
different genes or different CDS sequences remain separate. A client is
supported once per distinct sample, regardless of fragment position or number
of hits. The ``3_of_6`` through ``6_of_6`` directories are *exact* support
categories, not cumulative minimum thresholds; clients with one or two
supporting samples remain in the audit but have no such category output.

``candidate_audit.tsv`` records one decision per considered query/target.
``legitimate_TOPP2_hits.xlsx`` contains the audit and category summaries.
Each category has a client CSV and per-sample full-fusion FASTAs. Frame-class
and category FASTAs retain the input sequence but use generated headers, not
the complete original descriptions. ``client_fragment_positions_for_stepsix.tsv``
groups accepted assignments for clients supported in 3-6 samples by client,
sample, and exact 1-based inclusive amino-acid interval. Its ``Hit_Count`` and
summary ``Total_Fragment_Count`` count accepted query/target assignments, not
necessarily distinct biological fragments or molecules.

The audit flags fragments occurring in multiple same-gene CDS isoforms; this
is a sequence-substring ambiguity check and does not exclude the client from
recurrence. Results depend on upstream mapping and adaptor decisions, the
reference versions, and the six selected samples.

Execution
---------
Python 3, Biopython, and openpyxl are required. Run
``python3 consensus_nucleotide_hits.py --help`` for options. The companion
SLURM wrapper is specific to the original cluster. References, audit rows,
and accepted hits are held in memory. Output files are written directly and
overwritten on rerun; an error can leave partial or mixed results in an
existing output directory. Legacy files not written by this version are not
removed.
"""

import argparse
import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple

from Bio import SeqIO
from Bio.Seq import Seq


PROJECT_ROOT = Path(__file__).resolve().parents[4]
# The complete 20-nt viral leader prepended by STEPTHREE. Its final GAATTC is
# the shared EcoRI junction site; the cDNA insert must not duplicate it.
VIRUS_PREFIX = "ATGCTCGGGGATCCGAATTC"
FORWARD_ADAPTOR = "AAGC"
BLAST_TABLE_PREFIX = "blastn_hits_trimmed_3utr_concordant_"
MATCHED_FASTA_PREFIX = "matched_trimmed_3utr_concordant_"
EXPECTED_TOPP2_SAMPLES = 6
MIN_CLIENT_AA = 6


@dataclass(frozen=True)
class Dataset:
    """One TOPP2 sample and its BLASTn table/matched nucleotide FASTA."""

    sample: str
    table_path: Path
    fasta_path: Path


def open_text(path: Path):
    """Open plain or gzip-compressed text transparently."""

    if path.suffix == ".gz":
        return gzip.open(str(path), "rt")
    return path.open()


def parse_description(record) -> Dict[str, str]:
    """Parse key=value fields from a concordant FASTA description."""

    fields: Dict[str, str] = {}
    for item in record.description.split()[1:]:
        key, separator, value = item.partition("=")
        if separator:
            fields[key] = value
    return fields


def discover_datasets(input_dir: Path) -> List[Dataset]:
    """Discover exactly the six TOPP2 nucleotide BLASTn result pairs."""

    datasets: List[Dataset] = []
    for table_path in sorted(input_dir.glob(f"{BLAST_TABLE_PREFIX}*_TOPP2_*.tsv")):
        sample = table_path.name[len(BLAST_TABLE_PREFIX):-len(".tsv")]
        fasta_path = input_dir / f"{MATCHED_FASTA_PREFIX}{sample}.fasta.gz"
        if not fasta_path.is_file():
            raise FileNotFoundError(
                f"Matched nucleotide FASTA not found for {sample}: {fasta_path}"
            )
        datasets.append(Dataset(sample, table_path, fasta_path))
    if len(datasets) != EXPECTED_TOPP2_SAMPLES:
        raise ValueError(
            f"Expected {EXPECTED_TOPP2_SAMPLES} TOPP2 BLASTn tables; "
            f"found {len(datasets)} in {input_dir}"
        )
    return datasets


def read_sequences(path: Path) -> Dict[str, str]:
    """Load a FASTA reference by exact record ID."""

    sequences: Dict[str, str] = {}
    with open_text(path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in sequences:
                raise ValueError(f"Duplicate FASTA ID {record.id} in {path}")
            sequence = str(record.seq).upper()
            if not sequence:
                raise ValueError(f"Empty FASTA sequence {record.id} in {path}")
            sequences[record.id] = sequence
    if not sequences:
        raise ValueError(f"No FASTA records found in {path}")
    return sequences


def build_isoform_collapse_map(
    cds_sequences: Dict[str, str],
    gff_annotations: Dict[str, Dict[str, str]],
) -> Dict[str, str]:
    """Map same-gene isoforms with identical CDS to one representative.

    Identical-CDS isoforms share one coordinate system and therefore one client
    identity. Distinct CDS isoforms remain separate clients even when they
    belong to the same gene.
    """

    # Group only within a gene: identical CDS strings from different genes
    # must not pool sample support. The smallest transcript ID is stable.
    groups: Dict[Tuple[str, str], List[str]] = defaultdict(list)
    for target_id, cds in cds_sequences.items():
        gene_id = gff_annotations.get(target_id, {}).get(
            "Gene_ID", target_id.split(".")[0]
        )
        groups[(gene_id, cds.upper())].append(target_id)

    collapse_map: Dict[str, str] = {}
    for target_ids in groups.values():
        if len(target_ids) > 1:
            representative = sorted(target_ids)[0]
            for target_id in target_ids:
                collapse_map[target_id] = representative
    return collapse_map


def build_client_ids(
    cds_sequences: Dict[str, str],
    gff_annotations: Dict[str, Dict[str, str]],
    isoform_collapse_map: Dict[str, str],
) -> Dict[str, str]:
    """Build the recurrence key from gene and representative identical-CDS ID.

    The peptide fragment and its coordinates are intentionally absent from
    this key: both vary between valid hits to the same client. Including the
    gene prevents identical CDS sequences from unrelated genes being merged.
    """

    client_ids: Dict[str, str] = {}
    for target_id in cds_sequences:
        gene_id = gff_annotations.get(target_id, {}).get(
            "Gene_ID", target_id.split(".")[0]
        )
        representative = isoform_collapse_map.get(target_id, target_id)
        client_ids[target_id] = f"{gene_id}|{representative}"
    return client_ids


def add_client_fragment_coordinates(
    row: Dict[str, str],
    cds_sequences: Dict[str, str],
    cds_annotations: Dict[str, Dict[str, object]],
) -> None:
    """Add full-protein length and one-based inclusive fragment coordinates.

    ``Transcript_Interval`` is mapped through the annotated CDS start into the
    client protein coordinate system. The complete reference CDS supplies the
    plotted protein length; the first stop codon is not counted as an amino
    acid.
    """

    if row["Candidate_Status"] != "accept":
        return

    target_id = row["Target_ID"]
    cds_sequence = cds_sequences.get(target_id)
    annotation = cds_annotations.get(target_id)
    interval = parse_interval(row["Transcript_Interval"])
    if (
        cds_sequence is None
        or annotation is None
        or annotation.get("status") != "ok"
        or interval is None
    ):
        raise ValueError(
            f"Cannot determine accepted client coordinates for "
            f"{row['Record_ID']} -> {target_id}"
        )

    # Translate the transcript-relative interval into the reference CDS
    # coordinate system, skipping only the partial codon used for translation.
    cds_start = int(annotation["cds_start"])
    interval_start, _ = interval
    masked_start = max(interval_start, cds_start)
    leading_partial = int(row["CDS_Leading_Partial_Codon_Bases"])
    fragment_start = (masked_start - cds_start + leading_partial) // 3 + 1
    fragment_length = len(row["Masked_CDS_Protein"])

    complete_cds_length = len(cds_sequence) - len(cds_sequence) % 3
    full_translation = str(
        Seq(cds_sequence[:complete_cds_length]).translate(table=1)
    )
    first_stop = full_translation.find("*")
    protein_length = (
        first_stop if first_stop >= 0 else len(full_translation)
    )

    row["Client_Protein_Length_AA"] = str(protein_length)
    row["Fragment_Start_AA"] = str(fragment_start)
    row["Fragment_End_AA"] = str(fragment_start + fragment_length - 1)
    row["Fragment_AA_Length"] = str(fragment_length)


def consolidate_ambiguous_assignments(
    audit_rows: List[Dict[str, str]],
    cds_sequences: Dict[str, str],
    gff_annotations: Dict[str, Dict[str, str]],
    isoform_collapse_map: Dict[str, str],
) -> Set[str]:
    """Label accepted hits by whether their masked CDS fragment maps uniquely."""

    isoforms_by_gene: Dict[str, Set[str]] = defaultdict(set)
    cds_by_target = {
        target_id: cds.upper()
        for target_id, cds in cds_sequences.items()
    }
    for target_id in cds_by_target:
        gene_id = gff_annotations.get(target_id, {}).get(
            "Gene_ID", target_id.split(".")[0]
        )
        isoforms_by_gene[gene_id].add(target_id)

    ambiguous_outputs: Set[str] = set()
    for row in audit_rows:
        if row["Candidate_Status"] != "accept":
            continue
        fragment = row["Masked_CDS_Nucleotide_Sequence"].upper()
        if not fragment:
            row["Ambiguous_Isoform_Assignment"] = "No"
            continue

        gene_id = row["Gene_ID"]
        # This is an anywhere-in-CDS substring test, not a new alignment or
        # proof that the original read uniquely identifies either isoform.
        matching_isoforms = {
            target_id
            for target_id in isoforms_by_gene[gene_id]
            if fragment in cds_by_target[target_id]
        }
        if len(matching_isoforms) > 1:
            distinct_cds = {
                cds_by_target[target_id]
                for target_id in matching_isoforms
            }
            if len(distinct_cds) == 1:
                row["Ambiguous_Isoform_Assignment"] = (
                    f"Yes ({len(matching_isoforms)} identical isoforms)"
                )
            else:
                row["Ambiguous_Isoform_Assignment"] = (
                    f"Yes ({len(matching_isoforms)} distinct CDS isoforms)"
                )
            ambiguous_outputs.add(
                isoform_collapse_map.get(row["Target_ID"], row["Target_ID"])
            )
        else:
            row["Ambiguous_Isoform_Assignment"] = "No"
    return ambiguous_outputs


def build_cds_annotations(
    transcripts: Dict[str, str], cds_sequences: Dict[str, str]
) -> Dict[str, Dict[str, object]]:
    """
    Locate each CDS exactly once inside its cDNA.

    Coordinates are zero-based, start-inclusive and end-exclusive as in
    Python slicing. A status is recorded when a CDS
    cannot be located unambiguously because some transcripts may lack CDS
    annotations or share repeated sequence.
    """

    annotations: Dict[str, Dict[str, object]] = {}
    for transcript_id, transcript in transcripts.items():
        cds = cds_sequences.get(transcript_id)
        if cds is None:
            annotations[transcript_id] = {"status": "no_cds_annotation"}
            continue
        # Require exactly one full-CDS occurrence; guessing among repeated
        # positions would make the downstream reading phase ambiguous.
        first = transcript.find(cds)
        if first < 0:
            annotations[transcript_id] = {"status": "cds_not_found_in_transcript"}
        elif transcript.find(cds, first + 1) >= 0:
            annotations[transcript_id] = {"status": "cds_mapping_ambiguous"}
        else:
            annotations[transcript_id] = {
                "status": "ok",
                "cds_start": first,
                "cds_end": first + len(cds),
            }
    return annotations


def parse_gff_annotations(gff_path: Path) -> Dict[str, Dict[str, str]]:
    """
    Extract mRNA symbol and description annotations from the Araport11 GFF3.

    The GFF attributes for mRNA records provide the exact transcript ID, gene
    parent, symbol, and human-readable description.  CDS/protein/exon records
    are ignored here because the downstream summary is organized at mRNA level.
    """

    annotations: Dict[str, Dict[str, str]] = {}
    with open_text(gff_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "mRNA":
                continue
            attributes: Dict[str, str] = {}
            for item in fields[8].split(";"):
                key, separator, value = item.partition("=")
                if separator:
                    attributes[key] = value.replace("%2C", ",")
            transcript_id = attributes.get("ID", "")
            if not transcript_id:
                continue
            # GFF supplies labels for grouping; CDS boundaries come from
            # exact cDNA/CDS sequence matching, not GFF genomic coordinates.
            gene_id = attributes.get("Parent", "").split(".")[0]
            annotations[transcript_id] = {
                "Gene_ID": gene_id,
                "Symbol": attributes.get("symbol", ""),
                "Description": attributes.get(
                    "computational_description",
                    attributes.get("Note", ""),
                ).replace("%20", " "),
            }
    return annotations


def load_blast_hits(
    datasets: Iterable[Dataset],
) -> Dict[str, Dict[str, Set[str]]]:
    """
    Load target IDs for every query ID.

    The result is sample -> query -> target set, so a single sample can never
    inflate the support count for a target merely because BLAST emitted several
    isoforms or alignment rows.
    """

    sample_targets: Dict[str, Dict[str, Set[str]]] = {}
    for dataset in datasets:
        query_targets: Dict[str, Set[str]] = defaultdict(set)
        with dataset.table_path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"qseqid", "sseqid"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError(
                    f"BLAST table must contain qseqid and sseqid: "
                    f"{dataset.table_path}"
                )
            for row in reader:
                query_id = (row.get("qseqid") or "").strip()
                target_id = (row.get("sseqid") or "").strip()
                if query_id and target_id:
                    # Several HSP rows for the same query/subject still
                    # represent one candidate assignment in this sample.
                    query_targets[query_id].add(target_id)
        sample_targets[dataset.sample] = query_targets
    return sample_targets


def first_stop(sequence: str) -> Optional[int]:
    """Return the zero-based nucleotide position of the first stop codon."""

    complete_length = len(sequence) - (len(sequence) % 3)
    translation = str(Seq(sequence[:complete_length]).translate(table=1))
    stop_index = translation.find("*")
    if stop_index < 0:
        return None
    return stop_index * 3


def parse_interval(value: str) -> Optional[Tuple[int, int]]:
    """Parse a one-based inclusive interval such as 269-424."""

    try:
        start, end = (int(item) for item in value.split("-", 1))
    except (AttributeError, TypeError, ValueError):
        return None
    if start < 1 or end < start:
        return None
    return start - 1, end


def viral_leader_length(
    sequence: str, insert_length: int, adaptor_status: str
) -> Optional[int]:
    """Validate the leader length against explicit Stage A adaptor metadata."""
    if adaptor_status == "absent":
        if (
            sequence.startswith(VIRUS_PREFIX)
            and len(sequence) - len(VIRUS_PREFIX) == insert_length
        ):
            return len(VIRUS_PREFIX)
    elif adaptor_status == "present":
        viral_adaptor_prefix = VIRUS_PREFIX + FORWARD_ADAPTOR
        if (
            sequence.startswith(viral_adaptor_prefix)
            and len(sequence) - len(viral_adaptor_prefix) == insert_length
        ):
            return len(viral_adaptor_prefix)
    return None


def exact_transcript_match(
    record, target_id: str, transcripts: Dict[str, str]
) -> bool:
    """Whether the record insert exactly matches its annotated target interval."""

    sequence = str(record.seq).upper()
    metadata = parse_description(record)
    interval = parse_interval(metadata.get("interval", ""))
    transcript = transcripts.get(target_id)
    if not sequence.startswith(VIRUS_PREFIX) or interval is None:
        return False
    if transcript is None:
        return False
    # Header coordinates belong to the upstream-selected transcript. Every
    # alternative target is tested at those same coordinates, not realigned.
    interval_start, interval_end = interval
    leader_length = viral_leader_length(
        sequence,
        interval_end - interval_start,
        metadata.get("viral_adaptor", ""),
    )
    if leader_length is None:
        return False
    # Compare only the cDNA insert; the viral leader is not part of the target.
    insert = sequence[leader_length:]
    return (
        len(insert) == interval_end - interval_start
        and insert == transcript[interval_start:interval_end]
    )


def flag_ambiguous_isoform_assignments(
    candidate_rows: List[Tuple[Dict[str, str], bool]],
    cds_sequences: Optional[Dict[str, str]] = None,
) -> None:
    """Flag exact query matches assigned to multiple isoforms of one gene."""

    isoforms_by_gene: Dict[str, Set[str]] = defaultdict(set)
    for row, is_exact_match in candidate_rows:
        if is_exact_match:
            isoforms_by_gene[row["Gene_ID"]].add(row["Target_ID"])

    for row, is_exact_match in candidate_rows:
        isoforms = isoforms_by_gene[row["Gene_ID"]]
        if is_exact_match and len(isoforms) > 1:
            if cds_sequences is not None:
                distinct_cds = {
                    cds_sequences[target_id].upper()
                    for target_id in isoforms
                    if target_id in cds_sequences
                }
                if len(distinct_cds) == 1:
                    label = f"Yes ({len(isoforms)} identical isoforms)"
                else:
                    label = f"Yes ({len(distinct_cds)} distinct CDS isoforms)"
            else:
                label = f"Yes ({len(isoforms)} isoforms)"
            row["Ambiguous_Isoform_Assignment"] = (
                label
            )
        else:
            row["Ambiguous_Isoform_Assignment"] = "No"


def classify_candidate(
    record,
    target_id: str,
    transcripts: Dict[str, str],
    cds_annotations: Dict[str, Dict[str, object]],
    gff_annotations: Dict[str, Dict[str, str]],
) -> Dict[str, str]:
    """
    Apply the in-frame and 5'UTR legitimacy rules to one query/target pair.

    Frame is determined from nucleotide 1, the known viral coat-protein ATG.
    No cDNA bases are removed to make a candidate agree with the CDS frame.
    Partial CDS-codon bases may be skipped later when deriving the client
    peptide, but are retained in the nucleotide sequence fields.
    """

    metadata = parse_description(record)
    interval = parse_interval(metadata.get("interval", ""))
    transcript = transcripts.get(target_id)
    base = {
        "Record_ID": record.id,
        "Sample": "",
        "Target_ID": target_id,
        "Client_ID": "",
        "Gene_ID": gff_annotations.get(target_id, {}).get("Gene_ID", target_id.split(".")[0]),
        "Symbol": gff_annotations.get(target_id, {}).get("Symbol", ""),
        "Description": gff_annotations.get(target_id, {}).get("Description", ""),
        "Transcript_Interval": metadata.get("interval", ""),
        "Viral_Adaptor_Present": "",
        "Viral_Leader_Length": "",
        "Ambiguous_Isoform_Assignment": "No",
        "Candidate_Status": "",
        "Rejection_Reason": "",
        "Fusion_Class": "",
        "Frame_Status": "",
        "Viral_Phase_at_CDS": "",
        "CDS_Phase_at_Overlap": "",
        "Stop_Codon_Before_CDS_ATG": "",
        "CDS_Leading_Partial_Codon_Bases": "",
        "Masked_CDS_Nucleotide_Length": "",
        "Masked_CDS_Nucleotide_Sequence": "",
        "Translatable_CDS_Nucleotide_Length": "",
        "Translated_Client_AA_Length": "",
        "Client_Protein_Length_AA": "",
        "Fragment_Start_AA": "",
        "Fragment_End_AA": "",
        "Fragment_AA_Length": "",
        "Minimum_Required_AA_Length": str(MIN_CLIENT_AA),
        "Masked_CDS_Protein": "",
    }

    sequence = str(record.seq).upper()
    adaptor_status = metadata.get("viral_adaptor", "")
    # An ambiguous boundary changes the possible fusion phase; do not make a
    # frame call from the provisional sequence representation.
    if adaptor_status == "ambiguous":
        base["Viral_Adaptor_Present"] = "ambiguous"
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "ambiguous_viral_adaptor_junction"
        return base
    if adaptor_status not in ("present", "absent"):
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "viral_adaptor_status_missing_or_invalid"
        return base
    if not sequence.startswith(VIRUS_PREFIX):
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "missing_viral_ATG_prefix"
        return base
    if transcript is None:
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "target_absent_from_transcriptome"
        return base
    if interval is None:
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "invalid_transcript_interval"
        return base

    interval_start, interval_end = interval
    leader_length = viral_leader_length(
        sequence, interval_end - interval_start, adaptor_status
    )
    if leader_length is None:
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "insert_length_does_not_match_interval"
        return base
    base["Viral_Adaptor_Present"] = (
        "yes" if adaptor_status == "present" else "no"
    )
    base["Viral_Leader_Length"] = str(leader_length)
    # Exclude the complete viral leader and optional adaptor from cDNA checks.
    insert = sequence[leader_length:]
    if insert != transcript[interval_start:interval_end]:
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "insert_sequence_does_not_match_transcript"
        return base

    cds = cds_annotations.get(target_id, {"status": "no_cds_annotation"})
    if cds["status"] != "ok":
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = str(cds["status"])
        return base

    cds_start = int(cds["cds_start"])
    cds_end = int(cds["cds_end"])

    # Coordinate comparisons are half-open in transcript space. A candidate
    # without CDS overlap has no CDS phase at which to classify the fusion.
    overlap_start = max(interval_start, cds_start)
    overlap_end = min(interval_end, cds_end)
    if overlap_start >= overlap_end:
        if interval_end <= cds_start:
            base["Fusion_Class"] = "5UTR_only"
            base["Candidate_Status"] = "reject"
            base["Rejection_Reason"] = "no_CDS_overlap"
        else:
            base["Fusion_Class"] = "3UTR_only"
            base["Candidate_Status"] = "reject"
            base["Rejection_Reason"] = "no_CDS_overlap"
        return base

    fragment_offset = overlap_start - interval_start
    # This phase comparison uses the unmodified fusion sequence. A match means
    # translation initiated at the viral ATG enters the annotated CDS frame.
    # Both phases describe the same overlapping nucleotide: one measured from
    # the viral ATG, the other from the start of the reference CDS.
    viral_phase = (leader_length + fragment_offset) % 3
    cds_phase = (overlap_start - cds_start) % 3
    base["Viral_Phase_at_CDS"] = str(viral_phase)
    base["CDS_Phase_at_Overlap"] = str(cds_phase)
    base["Frame_Status"] = "in_frame" if viral_phase == cds_phase else "out_of_frame"

    if interval_start < cds_start:
        base["Fusion_Class"] = "5UTR_to_CDS"
        cds_atg_in_full_sequence = leader_length + (cds_start - interval_start)
    elif interval_start >= cds_start:
        base["Fusion_Class"] = "CDS"
        cds_atg_in_full_sequence = leader_length

    if base["Frame_Status"] != "in_frame":
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "out_of_frame"
        return base

    # Check before extracting client codons so a downstream CDS translation
    # cannot conceal a stop encountered in the viral reading frame.
    stop_position = first_stop(sequence)
    stop_before_cds = (
        stop_position is not None
        and stop_position < cds_atg_in_full_sequence
    )
    base["Stop_Codon_Before_CDS_ATG"] = "yes" if stop_before_cds else "no"
    if stop_before_cds:
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "stop_codon_before_CDS_ATG"
        return base

    # Extract the portion overlapping the annotated CDS for the client-peptide
    # audit. This does not alter the full-fusion frame-class FASTA outputs.
    masked_start = max(interval_start, cds_start)
    insert_offset = masked_start - interval_start
    masked_cds = insert[insert_offset:]
    masked_cds = masked_cds[:max(0, cds_end - masked_start)]
    base["Masked_CDS_Nucleotide_Length"] = str(len(masked_cds))
    base["Masked_CDS_Nucleotide_Sequence"] = masked_cds
    # A hit can begin partway through a CDS codon. Skip those bases only in
    # this temporary translation view; keep them in the reported nucleotide
    # fragment and in all full-fusion FASTA outputs.
    initial_codon_bases = (3 - ((masked_start - cds_start) % 3)) % 3
    translatable_cds = masked_cds[initial_codon_bases:]
    base["CDS_Leading_Partial_Codon_Bases"] = str(initial_codon_bases)
    complete_length = len(translatable_cds) - (len(translatable_cds) % 3)
    translated = str(
        Seq(translatable_cds[:complete_length]).translate(table=1)
    )
    first_stop_index = translated.find("*")
    client_protein = (
        translated if first_stop_index < 0 else translated[:first_stop_index]
    )
    # The nucleotide audit keeps a first stop codon, if present, while the
    # amino-acid count excludes it and any sequence after it.
    client_cds_length = len(client_protein) * 3
    if first_stop_index >= 0:
        client_cds_length += 3
    client_cds = (
        masked_cds[:initial_codon_bases]
        + translatable_cds[:client_cds_length]
    )
    base["Translatable_CDS_Nucleotide_Length"] = str(len(client_protein) * 3)
    base["Translated_Client_AA_Length"] = str(len(client_protein))
    # Keep the partial leading bases in the client nucleotide sequence. The
    # separate protein field is translated in the annotated CDS frame and
    # therefore is not necessarily recoverable by translating this fragment
    # from its first base.
    base["Masked_CDS_Nucleotide_Length"] = str(len(client_cds))
    base["Masked_CDS_Nucleotide_Sequence"] = client_cds
    base["Masked_CDS_Protein"] = client_protein
    if len(client_protein) < MIN_CLIENT_AA:
        base["Candidate_Status"] = "reject"
        base["Rejection_Reason"] = "client_cds_shorter_than_6_amino_acids"
        return base

    base["Candidate_Status"] = "accept"
    base["Rejection_Reason"] = ""
    return base


def fasta_records(handle) -> Iterator[Tuple[str, object]]:
    """Stream FASTA records while preserving the original Biopython record."""

    for record in SeqIO.parse(handle, "fasta"):
        yield record.id, record


def write_fasta(path: Path, records: Iterable[Tuple[str, str]]) -> None:
    """Write a simple, deterministic nucleotide FASTA."""

    with path.open("w") as handle:
        for record_id, sequence in records:
            handle.write(f">{record_id}\n")
            for start in range(0, len(sequence), 60):
                handle.write(sequence[start:start + 60] + "\n")


def write_xlsx(
    output_path: Path,
    audit_rows: List[Dict[str, str]],
    summaries: Dict[str, List[Dict[str, str]]],
) -> None:
    """Write the publication-facing XLSX workbook."""

    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font
        from openpyxl.utils import get_column_letter
    except ImportError as error:
        raise RuntimeError(
            "openpyxl is required to write the XLSX output"
        ) from error

    workbook = Workbook()
    audit_sheet = workbook.active
    audit_sheet.title = "Audit"

    audit_fields = list(audit_rows[0].keys()) if audit_rows else [
        "Record_ID", "Sample", "Target_ID", "Client_ID", "Gene_ID",
        "Symbol", "Description", "Ambiguous_Isoform_Assignment",
        "Candidate_Status", "Rejection_Reason",
    ]
    audit_sheet.append(audit_fields)
    for row in audit_rows:
        audit_sheet.append([row.get(field, "") for field in audit_fields])

    for threshold_name, threshold_rows in summaries.items():
        sheet = workbook.create_sheet(title=threshold_name)
        fields = [
            "Client_ID", "Gene_ID", "Representative_Target_ID", "Target_IDs",
            "Symbols", "Descriptions", "Client_Protein_Length_AA",
            "Total_Fragment_Count", "Support_Count", "Support_Samples",
            "Support_Fraction", "Ambiguous_Isoform_Assignment",
        ]
        sheet.append(fields)
        for row in threshold_rows:
            sheet.append([row.get(field, "") for field in fields])

    for sheet in workbook.worksheets:
        sheet.freeze_panes = "A2"
        for cell in sheet[1]:
            cell.font = Font(bold=True)
        for column_index, column_cells in enumerate(
            sheet.iter_cols(), start=1
        ):
            maximum = max(
                len(str(cell.value)) if cell.value is not None else 0
                for cell in column_cells
            )
            sheet.column_dimensions[get_column_letter(column_index)].width = min(
                max(maximum + 2, 12), 60
            )

    workbook.save(output_path)


def build_step_six_position_rows(
    client_hits: Dict[str, List[Dict[str, str]]],
    client_samples: Dict[str, Set[str]],
    client_representatives: Dict[str, str],
) -> List[Dict[str, str]]:
    """Aggregate accepted fragments by client, sample, and exact AA interval.

    This is a display aggregation after recurrence has already been decided
    from distinct samples per full client CDS. Grouping by interval here only
    calculates per-site ``Hit_Count``; it never requires hits to overlap or
    share a position to qualify the client.
    """

    position_rows: List[Dict[str, str]] = []
    for client_id, hits in client_hits.items():
        samples = sorted(client_samples[client_id])
        if not 3 <= len(samples) <= EXPECTED_TOPP2_SAMPLES:
            continue

        grouped_hits: Dict[Tuple[str, str, str], List[Dict[str, str]]] = (
            defaultdict(list)
        )
        for hit in hits:
            grouped_hits[(
                hit["Sample"],
                hit["Fragment_Start_AA"],
                hit["Fragment_End_AA"],
            )].append(hit)

        for (sample, start, end), site_hits in grouped_hits.items():
            first_hit = site_hits[0]
            target_ids = sorted({hit["Target_ID"] for hit in hits})
            position_rows.append({
                "Client_ID": client_id,
                "Gene_ID": first_hit["Gene_ID"],
                "Representative_Target_ID": client_representatives[client_id],
                "Target_IDs": ";".join(target_ids),
                "Client_Protein_Length_AA":
                    first_hit["Client_Protein_Length_AA"],
                "Support_Count": str(len(samples)),
                "Support_Samples": ";".join(samples),
                "Total_Fragment_Count": str(len(hits)),
                "Sample": sample,
                "Fragment_Start_AA": start,
                "Fragment_End_AA": end,
                "Fragment_AA_Length": str(int(end) - int(start) + 1),
                "Hit_Count": str(len(site_hits)),
                "Fragment_Protein": first_hit["Masked_CDS_Protein"],
            })

    return sorted(
        position_rows,
        key=lambda row: (
            row["Client_ID"],
            row["Sample"],
            int(row["Fragment_Start_AA"]),
            int(row["Fragment_End_AA"]),
        ),
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--blastn-dir",
        type=Path,
        default=PROJECT_ROOT / "STEPFOUR/11_21_2026/BLAST_RESULTS/ARAPORT11_CDNA_NUCLEOTIDE_FILTER",
    )
    parser.add_argument(
        "--transcriptome",
        type=Path,
        default=PROJECT_ROOT / "STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz",
    )
    parser.add_argument(
        "--cds-fasta",
        type=Path,
        default=PROJECT_ROOT / "STEPTHREE/Arabidopsis_transcriptome/Araport11_cds_20240409.gz",
    )
    parser.add_argument(
        "--gff",
        type=Path,
        default=PROJECT_ROOT / "STEPTHREE/Arabidopsis_transcriptome/Araport11_GFF3_genes_transposons.20250813.gff.gz",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "RESULTS",
    )
    args = parser.parse_args()

    # Build reference lookups once for all six datasets. Input references
    # must match the IDs and transcript coordinates used upstream.
    datasets = discover_datasets(args.blastn_dir)
    transcripts = read_sequences(args.transcriptome)
    cds_sequences = read_sequences(args.cds_fasta)
    cds_annotations = build_cds_annotations(transcripts, cds_sequences)
    gff_annotations = parse_gff_annotations(args.gff)
    isoform_collapse_map = build_isoform_collapse_map(
        cds_sequences, gff_annotations
    )
    client_ids_by_target = build_client_ids(
        cds_sequences, gff_annotations, isoform_collapse_map
    )
    client_target_ids: Dict[str, Set[str]] = defaultdict(set)
    for target_id, client_id in client_ids_by_target.items():
        client_target_ids[client_id].add(target_id)
    client_representatives = {
        client_id: min(target_ids)
        for client_id, target_ids in client_target_ids.items()
    }
    sample_targets = load_blast_hits(datasets)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    audit_rows: List[Dict[str, str]] = []
    # Keep replicate support and individual hits separately. The set ensures
    # each sample counts once for recurrence; the list preserves every accepted
    # fragment for the total and figure-position table.
    client_samples: Dict[str, Set[str]] = defaultdict(set)
    client_hits: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    accepted_by_sample: Dict[
        str, Set[Tuple[str, str, str, str]]
    ] = defaultdict(set)
    frame_records_by_sample: Dict[
        str, Dict[str, Set[Tuple[str, str]]]
    ] = defaultdict(lambda: {"in_frame": set(), "out_of_frame": set()})
    ambiguous_adaptor_records_by_sample: Dict[
        str, Set[Tuple[str, str]]
    ] = defaultdict(set)

    for dataset in datasets:
        with open_text(dataset.fasta_path) as handle:
            for record_id, record in fasta_records(handle):
                metadata = parse_description(record)
                if metadata.get("viral_adaptor") not in (
                    "present",
                    "absent",
                    "ambiguous",
                ):
                    raise ValueError(
                        f"Missing or invalid viral_adaptor metadata in "
                        f"{dataset.fasta_path}: {record.id}. Regenerate the "
                        "paired-trimming through STEPFOUR outputs."
                    )
                # Always include the upstream reconstruction target when
                # present, even if BLAST did not report it for this query.
                target_ids = set(sample_targets[dataset.sample].get(record_id, set()))
                if metadata.get("transcript"):
                    target_ids.add(metadata["transcript"])
                if not target_ids:
                    continue

                candidate_rows: List[Tuple[Dict[str, str], bool]] = []
                for target_id in sorted(target_ids):
                    row = classify_candidate(
                        record,
                        target_id,
                        transcripts,
                        cds_annotations,
                        gff_annotations,
                    )
                    row["Sample"] = dataset.sample
                    row["Client_ID"] = client_ids_by_target.get(target_id, "")
                    if row["Candidate_Status"] == "accept":
                        if not row["Client_ID"]:
                            raise ValueError(
                                f"No client identity for accepted target "
                                f"{target_id}"
                            )
                        add_client_fragment_coordinates(
                            row, cds_sequences, cds_annotations
                        )
                    if row["Rejection_Reason"] == "ambiguous_viral_adaptor_junction":
                        ambiguous_adaptor_records_by_sample[dataset.sample].add(
                            (record.id, str(record.seq))
                        )
                    # Record the frame independently of final acceptance:
                    # later stop or length checks can reject an in-frame row.
                    frame_status = row["Frame_Status"]
                    if frame_status in ("in_frame", "out_of_frame"):
                        frame_records_by_sample[dataset.sample][
                            frame_status
                        ].add(
                            (
                                f"{record.id}__{target_id}",
                                str(record.seq),
                            )
                        )
                    candidate_rows.append((
                        row,
                        exact_transcript_match(record, target_id, transcripts),
                    ))

                    if row["Candidate_Status"] == "accept":
                        client_id = row["Client_ID"]
                        # The client key identifies the full CDS, not this
                        # fragment's peptide or location. Add the sample once
                        # but retain every hit separately for plotting.
                        client_samples[client_id].add(dataset.sample)
                        client_hits[client_id].append(row)
                        accepted_by_sample[dataset.sample].add(
                            (
                                client_id,
                                target_id,
                                record.id,
                                str(record.seq),
                            )
                        )

                flag_ambiguous_isoform_assignments(
                    candidate_rows, cds_sequences
                )
                for row, _ in candidate_rows:
                    audit_rows.append(row)

    # Ambiguity is an annotation on accepted assignments, not an additional
    # rejection gate or a change to the already accumulated sample support.
    consolidate_ambiguous_assignments(
        audit_rows,
        cds_sequences,
        gff_annotations,
        isoform_collapse_map,
    )
    ambiguous_clients = {
        row["Client_ID"]
        for row in audit_rows
        if row["Candidate_Status"] == "accept"
        and row["Ambiguous_Isoform_Assignment"] != "No"
    }
    position_rows = build_step_six_position_rows(
        client_hits,
        client_samples,
        client_representatives,
    )

    for dataset in datasets:
        for frame_status, folder_name in (
            ("in_frame", "IN_FRAME"),
            ("out_of_frame", "OUT_OF_FRAME"),
        ):
            frame_dir = args.output_dir / folder_name
            frame_dir.mkdir(parents=True, exist_ok=True)
            write_fasta(
                frame_dir / f"{dataset.sample}_{frame_status}.fasta",
                sorted(frame_records_by_sample[dataset.sample][frame_status]),
            )
        ambiguous_dir = args.output_dir / "AMBIGUOUS_ADAPTOR"
        ambiguous_dir.mkdir(parents=True, exist_ok=True)
        write_fasta(
            ambiguous_dir / f"{dataset.sample}_ambiguous_adaptor.fasta",
            sorted(ambiguous_adaptor_records_by_sample[dataset.sample]),
        )

    summaries: Dict[str, List[Dict[str, str]]] = {}
    for threshold in (3, 4, 5, 6):
        threshold_rows: List[Dict[str, str]] = []
        threshold_name = f"{threshold}_of_6"
        threshold_dir = args.output_dir / threshold_name
        threshold_dir.mkdir(parents=True, exist_ok=True)

        # These are exact replicate-count categories (3, 4, 5, or 6 samples).
        # A client's fragment coordinates and number of hits in a sample do
        # not change its support count.
        qualifying = sorted(
            client_id
            for client_id, samples in client_samples.items()
            if len(samples) == threshold
        )
        qualifying_set = set(qualifying)
        for client_id in qualifying:
            samples = sorted(client_samples[client_id])
            # Hits count query/target assignments. Multiple target assignments
            # may describe the same reconstructed query and inflate this
            # count relative to the number of distinct molecules.
            hits = client_hits[client_id]
            representative_hit = hits[0]
            target_ids = sorted({hit["Target_ID"] for hit in hits})
            threshold_rows.append({
                "Client_ID": client_id,
                "Gene_ID": representative_hit["Gene_ID"],
                "Representative_Target_ID": client_representatives[client_id],
                "Target_IDs": ";".join(target_ids),
                "Symbols": ";".join(sorted({
                    hit["Symbol"] for hit in hits if hit["Symbol"]
                })),
                "Descriptions": ";".join(sorted({
                    hit["Description"] for hit in hits if hit["Description"]
                })),
                "Client_Protein_Length_AA":
                    representative_hit["Client_Protein_Length_AA"],
                "Total_Fragment_Count": str(len(hits)),
                "Support_Count": str(len(samples)),
                "Support_Samples": ";".join(samples),
                "Support_Fraction": f"{len(samples)}/{EXPECTED_TOPP2_SAMPLES}",
                "Ambiguous_Isoform_Assignment": (
                    "Yes" if client_id in ambiguous_clients else "No"
                ),
            })
        summaries[threshold_name] = threshold_rows

        csv_path = threshold_dir / "legitimate_client_proteins.csv"
        fields = [
            "Client_ID", "Gene_ID", "Representative_Target_ID", "Target_IDs",
            "Symbols", "Descriptions", "Client_Protein_Length_AA",
            "Total_Fragment_Count", "Support_Count", "Support_Samples",
            "Support_Fraction", "Ambiguous_Isoform_Assignment",
        ]
        with csv_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(threshold_rows)

        for dataset in datasets:
            records: List[Tuple[str, str]] = []
            for client_id, target_id, record_id, sequence in sorted(
                accepted_by_sample[dataset.sample]
            ):
                if client_id in qualifying_set:
                    records.append(
                        (
                            f"{dataset.sample}__{record_id}__{target_id}",
                            sequence,
                        )
                    )
            write_fasta(
                threshold_dir / f"{dataset.sample}_client_fusions.fasta",
                records,
            )

    positions_path = args.output_dir / "client_fragment_positions_for_stepsix.tsv"
    position_fields = [
        "Client_ID", "Gene_ID", "Representative_Target_ID", "Target_IDs",
        "Client_Protein_Length_AA", "Support_Count", "Support_Samples",
        "Total_Fragment_Count", "Sample", "Fragment_Start_AA",
        "Fragment_End_AA", "Fragment_AA_Length", "Hit_Count",
        "Fragment_Protein",
    ]
    with positions_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=position_fields, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(position_rows)

    audit_path = args.output_dir / "candidate_audit.tsv"
    audit_fields = [
        "Record_ID", "Sample", "Target_ID", "Client_ID", "Gene_ID",
        "Symbol", "Description",
        "Transcript_Interval", "Viral_Adaptor_Present", "Viral_Leader_Length",
        "Candidate_Status", "Rejection_Reason", "Fusion_Class", "Frame_Status",
        "Viral_Phase_at_CDS",
        "CDS_Phase_at_Overlap", "Stop_Codon_Before_CDS_ATG",
        "CDS_Leading_Partial_Codon_Bases", "Masked_CDS_Nucleotide_Length",
        "Translatable_CDS_Nucleotide_Length",
        "Translated_Client_AA_Length", "Client_Protein_Length_AA",
        "Fragment_Start_AA", "Fragment_End_AA", "Fragment_AA_Length",
        "Minimum_Required_AA_Length",
        "Masked_CDS_Nucleotide_Sequence", "Masked_CDS_Protein",
        "Ambiguous_Isoform_Assignment",
    ]
    with audit_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=audit_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows)

    write_xlsx(
        args.output_dir / "legitimate_TOPP2_hits.xlsx",
        audit_rows,
        summaries,
    )

    print(f"Processed TOPP2 samples: {len(datasets)}")
    print(f"Candidate/target audit rows: {len(audit_rows)}")
    print(f"Accepted distinct client CDS identities: {len(client_samples)}")
    for threshold in (3, 4, 5, 6):
        print(
            f"{threshold}/6 client proteins: "
            f"{len(summaries[f'{threshold}_of_6'])}"
        )
    print(f"STEP SIX fragment-position rows: {len(position_rows)}")
    print(f"Outputs written under: {args.output_dir}")


if __name__ == "__main__":
    main()
"""
Job ID: 39627760
Compute host: rome089
Started: Wed Dec 16 08:54:29 EST 2026
Working directory: /scratch/adownie/TOPP2
/usr/bin/python3
Validated six BLASTn table/FASTA pairs and all reference files.
Transcriptome: /scratch/adownie/TOPP2/STEPTHREE/Arabidopsis_transcriptome/Araport11_cdna_20240409.gz
CDS reference: /scratch/adownie/TOPP2/STEPTHREE/Arabidopsis_transcriptome/Araport11_cds_20240409.gz
GFF3 annotations: /scratch/adownie/TOPP2/STEPTHREE/Arabidopsis_transcriptome/Araport11_GFF3_genes_transposons.20250813.gff.gz
Processed TOPP2 samples: 6
Candidate/target audit rows: 246437
Accepted distinct client CDS identities: 820
3/6 client proteins: 85
4/6 client proteins: 30
5/6 client proteins: 8
6/6 client proteins: 7
STEP SIX fragment-position rows: 706
Outputs written under: /scratch/adownie/TOPP2/STEPFIVE/APPLY_FILTERS/ALL_IN/11_23_2026nt/RESULTS
Completed: Wed Dec 16 08:57:32 EST 2026

"""