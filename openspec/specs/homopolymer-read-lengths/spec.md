# homopolymer-read-lengths Specification

## Purpose

Measures, for every panel homopolymer in every aligned sample, the run length observed in each read, so that later
steps can model sequencing noise and classify homopolymer variants from per-strand length distributions.

## Requirements

### Requirement: Cover every sample and every homopolymer
The step SHALL process every final BAM in `work/bam/` and every homopolymer in `results/warmup_homopolymers.tsv`,
and SHALL fail with a clear message when either input is missing. A homopolymer with no counted reads in a sample
SHALL still appear in the read-filter table for that sample with zero counts.

#### Scenario: Full cohort run
- **WHEN** the step runs after all 67 samples are aligned
- **THEN** the read-filter table has one row per sample × homopolymer × strand (67 × 448 × 2 rows)

#### Scenario: Missing inputs
- **WHEN** `work/bam/` holds no BAMs or the warm-up table does not exist
- **THEN** the step exits with a non-zero status and names the step that produces the missing input

### Requirement: Length is measured between anchors, independent of indel placement
For a homopolymer occupying reference positions [start, end) (0-based, half-open), the observed length in a read
SHALL be the number of read bases strictly between the read bases aligned to reference positions `start - 1` and
`end` (the anchors). The result SHALL NOT depend on where inside the run the aligner placed an insertion or deletion.

#### Scenario: Reference-length read
- **WHEN** a read matches the reference across a 7-base run and its flanks
- **THEN** its observed length is 7

#### Scenario: One-base deletion placed anywhere in the run
- **WHEN** two reads carry a 1-base deletion in a 7-base run, one with the deletion at the run's first base and one at
  its last base
- **THEN** both reads have observed length 6

#### Scenario: Whole-run deletion
- **WHEN** a read's alignment deletes every base of the run while both anchors align
- **THEN** its observed length is 0

### Requirement: Only trustworthy reads are counted
A read SHALL be counted only if it is mapped, primary, has mapping quality ≥ 20, aligns at least 3 consecutive
reference bases on each side of the run (the anchor plus 2 more) with read bases equal to the reference and no
insertion or deletion among them, and every read base between the anchors equals the homopolymer base. Reads that
are secondary, supplementary, unmapped or below the mapping-quality cut SHALL be ignored without being counted as
excluded.

#### Scenario: Indel in the flank
- **WHEN** a read has a 1-base insertion between the anchor and the next flank base
- **THEN** the read is not counted and is recorded as excluded for flank mismatch or indel

#### Scenario: Impure run
- **WHEN** the read bases between the anchors are `AAACAAA` for an A homopolymer
- **THEN** the read is not counted and is recorded as excluded for an impure run

#### Scenario: Read ends inside the flank
- **WHEN** a read's alignment starts or ends within 3 bases of the run without soft-clipping
- **THEN** the read is not counted and is recorded as excluded for not spanning

#### Scenario: Soft-clip next to the run
- **WHEN** a read's soft-clip boundary falls within 5 reference bases of either end of the run
- **THEN** the read is not counted and is recorded as excluded for soft-clipping, even if it would otherwise span

### Requirement: Length counts per sample, homopolymer, strand and length
The step SHALL write `results/hp_length_counts.tsv` with one row per sample × homopolymer × strand × observed length
that has at least one counted read, with columns identifying the sample, its group (tumor/blood), the homopolymer
(chrom, start, end, base, reference length), the strand (`+`/`-`), the observed length and the read count.

#### Scenario: Counts add up
- **WHEN** the counts for one sample, homopolymer and strand are summed over observed lengths
- **THEN** the sum equals the counted-reads value for the same key in the read-filter table

#### Scenario: Replicates are kept apart
- **WHEN** the cohort contains technical replicates (for example B351_26 and B351_27)
- **THEN** each replicate has its own rows under its own sample ID

### Requirement: Excluded reads are accounted for
The step SHALL write `results/hp_read_filter.tsv` with one row per sample × homopolymer × strand giving the number of
eligible reads overlapping the homopolymer, the number counted, and the number excluded for each reason: not
spanning, soft-clipped, flank mismatch or indel, impure run. Each eligible read SHALL be assigned exactly one outcome,
checked in the order soft-clipped, not spanning, flank, impure, so a read clipped next to the run counts as clipped
even when it also fails to span.

#### Scenario: Outcomes partition the reads
- **WHEN** a row of the read-filter table is read
- **THEN** counted plus all exclusion counts equals the eligible reads for that row

### Requirement: Homopolymer annotation travels with the counts
Both output tables SHALL be joinable to the warm-up table on (chrom, start, end), and the read-filter table SHALL
carry the warm-up's gene, amplicon, distance to edge and crosses-edge columns, so that homopolymers inside primer
regions can be told apart downstream. Edge homopolymers SHALL be measured like all others, not dropped.

#### Scenario: Edge homopolymer present
- **WHEN** a homopolymer from the warm-up table crosses an amplicon edge
- **THEN** it appears in the read-filter table with crosses-edge set to true

### Requirement: Reproducible and checkable
The step SHALL be one command, deterministic for the same inputs, and SHALL run a built-in self-check of the length
and filter logic on synthetic reads before processing samples, refusing to run if the check fails.

#### Scenario: Re-run gives identical tables
- **WHEN** the step is run twice on the same BAMs
- **THEN** both output tables are byte-identical

#### Scenario: Self-check guards the logic
- **WHEN** the length or filter logic is changed so that a synthetic deletion or flank-indel case is misjudged
- **THEN** the step stops before reading any BAM
