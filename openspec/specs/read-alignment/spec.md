# read-alignment Specification

## Purpose

Turns the organisers' raw Ion Torrent FASTQ files into per-sample hg19 alignments, and certifies with QC that those
alignments are fit for measuring homopolymer lengths in later steps.

## Requirements

### Requirement: One alignment per input sample
The system SHALL produce exactly one coordinate-sorted, indexed BAM for every FASTQ file under
`BioHackathon_ALT_2026/tumor/` and `BioHackathon_ALT_2026/blood/`, aligned to the provided hg19 reference. The BAM
SHALL be named after the sample (the FASTQ file stem) and its header SHALL record the sample ID and its group
(`tumor` or `blood`).

#### Scenario: Full cohort is aligned
- **WHEN** the alignment step runs on the provided data
- **THEN** there are 67 BAMs (38 tumor, 29 blood), each with an index, each named after its FASTQ stem

#### Scenario: Sample identity is recoverable from the BAM alone
- **WHEN** a downstream step opens any produced BAM
- **THEN** it can read the sample ID and the group (`tumor`/`blood`) from the BAM header without consulting file paths

#### Scenario: Technical replicates stay separate
- **WHEN** the input contains two files for one tumor (e.g. `B351_26` and `B351_27`)
- **THEN** each file yields its own BAM; replicates are not merged

### Requirement: All reads are preserved
The system SHALL keep every input read in the BAM, including unmapped reads. It MUST NOT mark or remove duplicates
and MUST NOT downsample.

#### Scenario: Read counts are conserved
- **WHEN** a sample has N reads in its FASTQ
- **THEN** its BAM contains N primary records (mapped plus unmapped)

#### Scenario: Amplicon reads with identical starts are kept
- **WHEN** many reads start at the same amplicon position
- **THEN** none of them are flagged as duplicates or dropped

### Requirement: Re-runs are safe and resumable
The system SHALL skip a sample whose BAM and index already exist and are complete, and SHALL never leave a partial
BAM at its final path after an interruption.

#### Scenario: Interrupted run is resumed
- **WHEN** a run is stopped midway and started again
- **THEN** finished samples are not re-aligned, unfinished ones are aligned from scratch, and every final BAM is valid

#### Scenario: Missing prerequisites
- **WHEN** the reference index or an input FASTQ is missing
- **THEN** the step stops with an error naming the missing file, before aligning anything

### Requirement: Per-sample alignment QC
The system SHALL report, for every sample: total reads, mapping rate, on-target rate against the 210-amplicon panel,
median and minimum per-amplicon depth, and the number of amplicons below a minimum depth.

#### Scenario: QC table covers the cohort
- **WHEN** alignment finishes
- **THEN** a QC table exists with one row per sample and the metrics above, plus sample ID and group

#### Scenario: Per-amplicon depth is available downstream
- **WHEN** a later step needs to know whether a homopolymer has enough coverage in a sample
- **THEN** it can look up the read depth of that homopolymer's amplicon in that sample from a per-sample × per-amplicon depth table

### Requirement: Soft-clipping near homopolymers is measured
The system SHALL measure, per sample and per homopolymer from the warm-up table, the fraction of overlapping reads
that are soft-clipped within a few bases of the homopolymer, because clipped indels would bias length counts toward
the reference.

#### Scenario: Clipping hotspot is visible
- **WHEN** an aligner systematically clips reads instead of calling an indel at some homopolymer
- **THEN** that homopolymer shows an elevated clipped fraction across samples in the QC output

### Requirement: Primer presence is determined
The system SHALL determine whether reads contain primer sequence by measuring how far aligned reads extend beyond the
edges of their amplicon, and SHALL report the result for the cohort.

#### Scenario: Primers not trimmed
- **WHEN** a substantial share of reads extends beyond amplicon edges by more than a few bases
- **THEN** the QC summary states that primers appear untrimmed, so homopolymers near amplicon edges need special handling downstream

### Requirement: Failing samples are flagged, not dropped
The system SHALL flag samples whose mapping rate, on-target rate or depth falls below configured thresholds, and
SHALL keep their BAMs and QC rows.

#### Scenario: Low-quality sample
- **WHEN** a sample's on-target rate is below the threshold
- **THEN** its QC row carries a flag naming the failed metric, and its BAM is still produced
