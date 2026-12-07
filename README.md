These are a series of steps used to take raw, Illumina paired-end reads from two phage display, _Arabidopsis thaliana_ seed libraries selected by recombinant, biochemically active,
TYPE ONE PROTEIN PHOSPHATASE2 (TOPP2) and provide a list of in-frame client proteins directly bound by the phosphatase. 

**STEPONE:** Demultiplexes the hits into three replications of hits from three replications of phage display seed library one, three replications of seed library two, and three 
replications from BOVINE SERUM ALBUMIN negative control, based on a 3 base pair bar code.

Demultiplex paired-end Illumina reads using a three-base barcode in R1 and a near-exact sequence motif at a fixed position in R1. Both mates of each accepted pair are written to 
the same sample output. Pairs that fail the checks go to the unassigned outputs. Assignment counts and percentages are printed at the end.

Important when moving this script to another computer:
- The two named input files must already be in the "RAW DATA" directory beside this script. The script does not locate or download the FASTQs.
- The output directory is created automatically if possible. Output files are written to a temporary directory and replace files with the same names only after both inputs have
     been processed and validated successfully.
- The compressed inputs are decompressed as they are read; no full-size uncompressed copies are created. The demultiplexed output files are also gzip compressed.

Program flow and data contract:
1. Resolve the input and output paths from this script's location, then check that both input files exist.
2. Read and validate one four-line record from each compressed FASTQ. Check sequence/quality lengths, normalize common `/1`/`/2` and Illumina mate markers, and require the R1 and
     R2 identifiers to match.
4. Use only the R1 sequence to choose an output: extract its three-base barcode from sequence positions 3-5, then compare the following fixed-length window with `motif`. A known
     barcode and a distance no greater than `motif_max_mismatch` are both required for sample assignment.
6. Write the original R1 and R2 records together to temporary sample files, or together to temporary unassigned files if an assignment check fails. Record the first 50 retained R1
     reads for each sample in a separate temporary Excel workbook; unassigned reads are not included. R2 is passed through unchanged; its sequence is not examined.
8. After both inputs end together and all records pass validation, replace the final output files with the completed temporary files, then report counts and percentages of input
     pairs processed for each barcode and unassigned.

The script expects ordinary four-line FASTQ records, matching record order and counts in the two mates, and sequence layout with the barcode at positions 3-5 and the motif starting 
immediately after the assumed five-base prefix. It checks record structure, sequence/quality lengths, paired identifiers, and that both files end together. It does not verify the 
first two prefix bases ("TC"); that remains an assumption of the input format.



**STEPTWO:** This program reads the 9 named, gzip-compressed R1 sample files produced by STEPONE. It does not read R2, combine mates, or process STEPONE's unassigned reads. Each input is 
processed independently.

For each R1 record, the program:
1. Parses the FASTQ sequence and its Phred quality scores.
2. Removes the fixed-length 5-prime prefix configured below. The prefix is assumed to contain a two-base read marker, a three-base barcode, and the constant sequence; the program does
     not check that those bases match.
4. If the remaining sequence starts with "AAGC", removes those four bases. Otherwise, prepends "AATTC" and assigns quality score 0 to those inserted bases.
5. At the three prime end of the R1 reads, the program removes the first occurrence of "AAGCTTG" and everything after it, if found.
6. Writes the trimmed record, preserving the remaining quality scores.
7. Writes a companion R1 record with the viral coat-protein start segment retained before the same trimmed sequence. The existing trimmed output is unchanged and remains the input
     used by the STEPTWO BSA filter.

Outputs are written beside this script:
- One gzip-compressed *_R1_trim.fastq.gz file for each successfully processed input sample.
- One gzip-compressed *_R1_trim_with_virus.fastq.gz companion per sample, containing the viral translation-start segment and the trimmed R1 sequence.
- One *_R1_validation.csv per sample, containing the first 100 record IDs and their before, trimmed, and virus-retained sequences (not a complete
  per-read validation report).
- processing_log.txt, containing each worker's result and elapsed run time.

The program uses up to 18 worker processes and streams both FASTQ outputs to limit per-sample memory use. `threshold` is defined below but is not used by the current trimming logic.

**STEPTHREE**

**STEPFOUR**

**STEPFIVE**

