# ion-torrent-error-motifs Specification

## Purpose

Evaluate whether Ion Torrent error motifs improve prioritization of unusually unstable short homopolymers and describe agreement with strand-specific deletion frequencies.

## Requirements

### Requirement: Reproducible reference matching
The analysis SHALL verify each local motif table by checksum and emit one record per eligible interval per table with forward and reverse distinct pattern counts derived solely from the reference context.

#### Scenario: Reverse match and repeated rows
- **WHEN** a wildcard pattern occurs twice in a table and matches only the reverse complement anchored at the target run
- **THEN** its contribution is one reverse match and zero forward matches

#### Scenario: Different run length
- **WHEN** the target length is four and a pattern specifies fourteen
- **THEN** the pattern contributes no match

#### Scenario: Invalid inputs
- **WHEN** a table is missing, changed or malformed, required context is unavailable or interval keys are ambiguous
- **THEN** the analysis identifies the offending input and stops before publishing results

### Requirement: Equal review budgets
The evaluation SHALL compare length, sequence, motif and combined rankings for each table on the same usable length-four loci with tumor instability ≥0.10 defining positives. Learned scores MUST hold out entire amplicons and exclude outcome-derived predictors. The analysis SHALL report pooled expected hits, precision and recall at 20, false reviews, average precision, four-per-fold hits, G-only controls and paired grouping sensitivity.

#### Scenario: Frozen cohort
- **WHEN** the current ALT inputs are evaluated
- **THEN** each strategy scores all 295 loci once out of fold or by a fixed rule and the sequence baseline recovers three of six positives at 20

#### Scenario: Tied cutoff
- **WHEN** 18 scores exceed a tie of five for the remaining two slots
- **THEN** each tied locus contributes 0.4 review slots regardless of row order

#### Scenario: Added value
- **WHEN** the combined strategy gains a TP53 site but loses another positive with equal weight
- **THEN** the report shows both changes and zero net gain from that exchange

### Requirement: Separate strand interpretation
The analysis SHALL assess tumor one-base deletion median allele frequencies after scoring across the entire eligible cohort. It MUST distinguish forward-only, reverse-only, bidirectional and unmatched sites and report denominators, missing observations, ties and background imbalance.

#### Scenario: Directional agreement
- **WHEN** a reverse-only site has a higher reverse deletion frequency than forward
- **THEN** it counts as concordant even if overall instability falls below 10%

#### Scenario: Ambiguity
- **WHEN** both orientations match, neither matches or a strand measurement is missing
- **THEN** the locus remains in ranking results and is excluded from directional agreement with a recorded reason

### Requirement: Auditable exploratory conclusions
The run SHALL preserve prior outputs and HG005, publish input provenance, per-site scores and review weights, metrics and a Ukrainian interpretation covering all positives, false alarms and limitations.

#### Scenario: Reporting evidence
- **WHEN** a motif overlaps a previously missed site
- **THEN** the report distinguishes overlap from top-20 inclusion, discloses prior inspection and chemistry uncertainty, and leaves biological origin unresolved

### Requirement: HG002 technical recurrence
The analysis SHALL report coverage and instability per run for all 964 frozen loci, pairwise agreement with run one, and complete-case recurrence by motif and base separately from ALT.

#### Scenario: Repeated instability
- **WHEN** three or four of four eligible runs reach 10%
- **THEN** the locus is a candidate for recurrent instability without inferring biological cause

#### Scenario: Missing coverage
- **WHEN** any run fails coverage
- **THEN** retain the QC reason and exclude the locus from complete-case categories
