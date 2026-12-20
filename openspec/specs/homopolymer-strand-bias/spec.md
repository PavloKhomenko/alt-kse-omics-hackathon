# homopolymer-strand-bias Specification

## Purpose

Tests, for every homopolymer length variant in every sample, whether the variant is carried evenly by both strands
relative to the coverage at that homopolymer, so that one-sided Ion Torrent artefacts can be told apart from variants
that behave like real DNA changes.

## Requirements

### Requirement: One test row per sample, homopolymer and observed non-reference length
The step SHALL read `results/hp_length_counts.tsv` and write `results/hp_strand_bias.tsv` with one row per
sample × homopolymer × observed length different from the reference length, carrying per-strand depth (all counted
reads at that homopolymer and strand), per-strand alt reads, overall and per-strand alt fraction, and the warm-up
annotation (gene, amplicon, distance to edge, crosses edge) and the sample's alignment QC flags. It SHALL fail with a
clear message naming the producing script when any input table is missing.

#### Scenario: Depth includes all lengths
- **WHEN** a sample has 900 forward reads at a homopolymer, 800 with the reference length, 60 one base shorter and 40
  one base longer
- **THEN** both the −1 and the +1 rows report forward depth 900, with 60 and 40 forward alt reads

#### Scenario: Alt seen on one strand only
- **WHEN** a length is observed only in forward reads
- **THEN** its row still reports the reverse depth, with 0 reverse alt reads

### Requirement: Coverage-aware strand test
The test SHALL compare the alt fraction on the forward strand with the alt fraction on the reverse strand (Fisher's
exact test on alt vs other reads × strand), not the variant's forward share against 50%. P-values SHALL be corrected
with Benjamini–Hochberg over all tested rows of the cohort.

#### Scenario: One-sided coverage, real heterozygous variant
- **WHEN** a homopolymer has 20 forward and 980 reverse reads and the variant is in 10 forward and 490 reverse reads
- **THEN** the row is `balanced`

#### Scenario: Even coverage, one-sided noise
- **WHEN** a homopolymer has 500 reads per strand and the variant is in 100 forward and 5 reverse reads
- **THEN** the row is `strand_biased` with dominant strand `+`

### Requirement: Status with explicit testability
Each row SHALL get exactly one status. `untestable` when either strand has fewer than 20 counted reads or the alt
length has fewer than 5 reads in total; otherwise `strand_biased` when the BH q-value is below 0.01 and the per-strand
alt fractions (with a 0.5 pseudo-count) differ at least 3-fold; otherwise `balanced`. Every row SHALL report the fold
and the strand with the higher alt fraction.

#### Scenario: Too few reads on one strand
- **WHEN** a homopolymer has 990 forward and 10 reverse counted reads
- **THEN** every alt row there is `untestable`, whatever its counts

#### Scenario: Significant but small difference
- **WHEN** per-strand alt fractions are 10% and 6.7% at depth 3000 per strand
- **THEN** the row is `balanced`, because the difference is under 3-fold even though it is significant

### Requirement: Cohort summary and report
The step SHALL write `results/hp_strand_bias_cohort.tsv` with one row per homopolymer × alt length × group giving the
number of samples where it was observed, testable and strand-biased (split by dominant strand), and median alt
fraction and fold; and `results/strand_bias_report.md`, a generated Markdown summary of status counts, bias by run
length, direction by base and length change, the most consistently biased variants, and high-fraction balanced
variants.

#### Scenario: Systematic artefact
- **WHEN** a variant is strand-biased on the reverse strand in every tumor where it is testable
- **THEN** its tumor cohort row has n_biased equal to n_testable and n_biased_fwd equal to 0

### Requirement: Reproducible and checkable
The step SHALL be one command, deterministic for the same inputs, and SHALL run a built-in self-check of the status
logic on synthetic counts (one-sided coverage heterozygous, even-coverage heterozygous, forward-only and reverse-only
noise, low strand depth, few alt reads, significant but under 3-fold) before reading any table.

#### Scenario: Re-run gives identical tables
- **WHEN** the step is run twice on the same inputs
- **THEN** all three outputs are byte-identical
