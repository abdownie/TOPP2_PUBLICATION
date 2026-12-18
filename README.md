# TOPP2 phage-display sequencing pipeline

This repository contains scripts for processing paired-end Illumina reads from
two *Arabidopsis thaliana* seed, phage display libraries selected with recombinant,
biochemically active TYPE ONE PROTEIN PHOSPHATASE 2 (TOPP2), alongside BOVINE SERUM
ALBUMIN (BSA) negative controls. The stages demultiplex and trim reads,
remove read pairs also detected in BSA-selected, negative control samples, 
reconstruct transcript-supported inserts, and classify candidate TOPP2 client 
fragments. A sequence match or recurrence is not, by itself, proof of direct 
binding, protein function, or biological activity.

## Pipeline at a glance

| Step | Purpose | Main output |
| --- | --- | --- |
| STEPONE | Demultiplex paired FASTQ reads by R1 barcode and motif. | Nine sample pairs and paired unassigned FASTQs. |
| STEPTWO | Trim mates together, then remove experimental pairs similar to BSA controls. | Six experimental paired FASTAs. |
| STEPTHREE | Find transcript-supported pairs, process the 3′ UTR, and translate from the viral start codon. | Concordant cDNA, processed cDNA, and translated FASTAs with reports. |
| STEPFOUR | Search translated proteins against the Araport11 protein reference with BLASTP. | Matched/unmatched protein FASTAs and BLAST reports. |
| STEPFIVE | Assess nucleotide fusions for coding-frame agreement and recurrent client-protein fragments. | Candidate audit, frame classes, recurrence summaries, and client outputs. |

Run the stages in order, and use each script's `--help` and configuration
sections to identify its inputs, paths, and options. The scripts use
environment-specific paths and are not all wired together as a turnkey
workflow; see [Configuration and handoff notes](#configuration-and-handoff-notes).

## STEPONE — demultiplex paired reads

Run `STEPONE/STEP ONE Demultiplex the BSA TOPP2 hits.py` on the paired,
gzip-compressed raw FASTQs named in the script. Place both files in
`STEPONE/RAW DATA/`. The script reads both mates in lockstep and checks FASTQ
record structure, sequence/quality lengths, matching normalized read IDs, and
matching file lengths.

Only R1 determines sample assignment. The script extracts the three-base
barcode from positions 3–5 and compares the fixed 23-base window immediately
after the assumed five-base prefix with the expected motif. A barcode must
match exactly and the motif may differ by at most three Levenshtein edits.
R2 is passed through unchanged with its R1 mate. The nine barcodes represent
three replicates from each of the two seed libraries and three BSA-control
replicates. Pairs with a short R1, unknown barcode, incomplete motif window,
or motif outside the allowed distance are written together to unassigned
files; they are not discarded.

Outputs are written under `STEPONE/TOPP2_BSA_demultiplexed/`: paired compressed
R1/R2 FASTQs for each barcode, `unassigned_R1.fastq.gz` and
`unassigned_R2.fastq.gz`, and one Excel workbook per sample with up to the
first 50 assigned R1 records. Outputs are staged and replace files with the
same names only after processing and validation succeed. The script assumes
the first two prefix bases are `TC` but does not check them.

## STEPTWO — pair-synchronous trimming and BSA filtering

The paired trimming entry point is
`STEPTWO/PAIRED_READ_TRIMMING_FUNCTION_TOPP2_BSA.py`. It reads each sample's R1
and R2 together, checks their IDs and record counts, and applies the R1 and R2
trimming rules. Required 5′ sequence matches are checked with bounded edit
distances. Candidate 3′ viral boundaries are checked against the opposite
mate; trimming is confirmed only with at least 25 aligned bases and 90%
identity. Unconfirmed candidate sequence is retained and reported. When
either mate fails its required 5′ match, neither trimmed read is kept: both
original records are written to their respective `UNFOUND` outputs.

Successful pairs produce compressed trimmed R1 and R2 FASTQs. R1 also has a
`_R1_trim_with_virus.fastq.gz` variant with the viral translation-start
segment retained. Its header records a `junction_probe` (up to 32 raw bases)
for later junction assessment. Per-sample validation CSVs contain the first
100 input pairs; the processing log reports run-wide counts. Do not run the
standalone R1 and R2 trimmers independently for this workflow, because their
outputs are not guaranteed to remain synchronized.

After paired trimming, run
`STEPTWO/Revised_filter_for_trimmed_R1_and_R2_pairs_TOPP2_BSA.py`. It combines
the three BSA-control replicate pairs as a comparison set and processes the
six experimental replicate pairs. A pair is removed only when both its R1
and R2 are within the configured 20%-of-read-length edit-distance limits of
the same negative-control pair. Retained mates are written as compressed
FASTA with generated IDs; the R1 header preserves `junction_probe`. Despite
the `UNIQUE_filtered` filename, repeated experimental records remain in the
output. Input qualities and original read IDs are not retained. The optional
`--resume` flag reuses output pairs that pass a structural completeness check;
it does not verify their provenance or expected record count.

## STEPTHREE — reference-supported inserts and translation

STEPTHREE consists of three scripts:

1. `STEPTHREE/A_CONCORDANT_PAIRS/identify_concordant_pairs.py` aligns distinct
   R1 and R2 sequences to the Araport11 cDNA reference with BLASTN. It retains
   pairs with compatible plus-strand R1 and minus-strand R2 alignments to the
   same transcript, subject to the configured identity and query-coverage
   thresholds. It uses the reference transcript interval between the reads to
   reconstruct the insert, adds the viral leader, and uses the R1
   `junction_probe` to assess whether the AAGC adaptor is present, absent, or
   ambiguous. It writes `concordant_<sample>.fasta.gz` and a per-pair
   `concordance_<sample>.csv`. The reconstructed sequence is reference-derived;
   it does not preserve read variants or unaligned ends.
2. `STEPTHREE/B_REMOVE_3UTR/remove_3utr.py` checks concordant records against
   the cDNA and 3′ UTR FASTAs. It trims only when the reference UTR is an exact
   transcript suffix and the read crosses the boundary with the complete
   preceding stop codon. The viral leader and stop codon are retained. Records
   that cannot be safely trimmed are passed through unchanged, with the reason
   recorded in `utr_report_<sample>.csv`. Each sample also gets a
   `trimmed_3utr_concordant_<sample>.fasta.gz` output.
3. `STEPTHREE/C_TRANSLATE_HITS/translate_hits.py` translates each processed
   nucleotide sequence from the viral coat-protein ATG in the viral reading
   frame, using the standard genetic code through the first in-frame stop.
   It writes `translated_trimmed_3utr_concordant_<sample>.faa.gz` and a
   `translation_report_<sample>.csv`. This translation does not establish
   agreement with the Arabidopsis coding frame; ambiguous adaptor records are
   translated as supplied rather than resolved or excluded.

Use compatible transcript and UTR references from the same annotation release.
The concordance and UTR reports retain decisions and reasons for review.

## STEPFOUR — BLASTP protein-reference filtering

`STEPFOUR/filter_araport11_hits.py` searches the STEPTHREE translated
`translated_*.faa.gz` queries against a gzip-compressed Araport11 protein
FASTA. It builds a temporary BLAST protein database, then runs BLASTP for each
sample (default E-value cutoff `1e-5`, up to 10 target sequences, and up to
eight sample workers). Queries with a BLASTP hit are written to
`matched_<sample>.faa.gz`; queries without hits go to
`unmatched_<sample>.faa.gz`. Per-query BLAST tabular hits and best-hit
summaries are written as TSV and CSV reports. The matched FASTA contains the
complete query, including the viral leader; BLASTP performs local alignments.

This step requires Biopython and the BLAST+ executables `makeblastdb` and
`blastp` on `PATH`. Use `--input-dir`, `--proteome`, and `--output-dir` to
select the translated queries, protein reference, and destination.

## STEPFIVE — nucleotide frame and client-fragment assessment

`STEPFIVE/consensus_nucleotide_hits.py` assesses nucleotide fusion candidates
using BLASTN hit tables, their matched nucleotide FASTAs, and compatible
Araport11 cDNA, CDS, and GFF3 references. For each candidate, it checks the
transcript interval, adaptor status, viral-to-CDS reading frame, and whether
an in-frame stop occurs before CDS entry. It rejects out-of-frame candidates
and candidates with a premature stop, then requires at least six amino acids
of CDS-overlapping fragment.

Accepted assignments are grouped by gene and identical full CDS sequence.
Support is counted once per distinct sample; `3_of_6` through `6_of_6` are
exact recurrence categories, not cumulative minimums. The script writes
`candidate_audit.tsv`, `legitimate_TOPP2_hits.xlsx`, frame-class FASTAs,
per-category client CSVs and full-fusion FASTAs, and
`client_fragment_positions_for_stepsix.tsv`. Ambiguous adaptor records are
audited separately and are not frame-classified. The reports support candidate
prioritization; they do not prove direct physical interaction.

Run `python3 STEPFIVE/consensus_nucleotide_hits.py --help` for the required
reference and input-directory options. Python, Biopython, and openpyxl are
required.

## Configuration and handoff notes

Before running on another machine, update environment-specific paths, sample
lists, and reference locations in the scripts or supply their command-line
options. In particular, check the following handoffs against the current
repository layout:

- The STEP TWO paired driver imports modules from
  `A_R1_READ_TRIMMING_FUNCTION_TOPP2_BSA/` and
  `A_R2_READ_TRIMMING_FUNCTION_TOPP2_BSA/`, but the checked-in STEP TWO
  directory currently contains the standalone R1/R2 modules at its top level
  rather than those import-package directories.
- STEP THREE's translation script and STEP FOUR's default query directory
  point to environment-specific locations that do not match the preceding
  stage's default output directories. Supply the actual STEP THREE translated
  FASTA directory to STEP FOUR.
- STEP FOUR performs BLASTP on protein FASTAs and writes protein match files.
  STEP FIVE instead requires six BLASTN hit tables and matched nucleotide
  FASTAs. The current STEP FOUR script does not create those STEP FIVE inputs;
  provide the required nucleotide-search outputs separately or reconcile the
  intended handoff before treating the repository as an end-to-end runnable
  pipeline.

Dependencies vary by stage: STEPONE uses RapidFuzz and openpyxl; STEPTWO uses
Biopython, RapidFuzz, and NumPy; STEPTHREE concordance requires Biopython and
BLAST+ (`makeblastdb`, `blastn`); STEPFOUR requires Biopython and BLAST+
(`makeblastdb`, `blastp`); and STEPFIVE requires Biopython and openpyxl.
