These are a series of steps used to take raw, Illumina paired-end reads from two phage display, _Arabidopsis thaliana_ seed libraries selected by recombinant, biochemically active,
TYPE ONE PROTEIN PHOSPHATASE2 (TOPP2) and provide a list of in-frame client proteins directly bound by the phosphatase. 

STEPONE demultiplexes the hits into three replications of hits from three replications of 
phage display seed library one, three replications of seed library two, and three 
replications from BOVINE SERUM ALBUMIN negative control, based on a 3 base pair bar code.



STEPTWO: This program reads the 9 named, gzip-compressed R1 sample files produced by STEPONE. 
It does not read R2, combine mates, or process STEPONE's unassigned reads. Each input is 
processed independently.

For each R1 record, the program:
1. Parses the FASTQ sequence and its Phred quality scores.
2. Removes the fixed-length 5-prime prefix configured below. The prefix is
   assumed to contain a two-base read marker, a three-base barcode, and the
   constant sequence; the program does not check that those bases match.
3. If the remaining sequence starts with "AAGC", removes those four bases.
   Otherwise, prepends "AATTC" and assigns quality score 0 to those inserted
   bases.
4. At the three prime end of the R1 reads, the program removes the first 
   occurrence of "AAGCTTG" and everything after it, if found.
5. Writes the trimmed record, preserving the remaining quality scores.
6. Writes a companion R1 record with the viral coat-protein start segment
   retained before the same trimmed sequence. The existing trimmed output is
   unchanged and remains the input used by the STEPTWO BSA filter.

Outputs are written beside this script:
- One gzip-compressed *_R1_trim.fastq.gz file for each successfully processed
  input sample.
- One gzip-compressed *_R1_trim_with_virus.fastq.gz companion per sample,
  containing the viral translation-start segment and the trimmed R1 sequence.
- One *_R1_validation.csv per sample, containing the first 100 record IDs and
  their before, trimmed, and virus-retained sequences (not a complete
  per-read validation report).
- processing_log.txt, containing each worker's result and elapsed run time.

The program uses up to 18 worker processes and streams both FASTQ outputs to
limit per-sample memory use. `threshold` is defined below but is not used by
the current trimming logic.

STEPTHREE

STEPFOUR

STEPFIVE

