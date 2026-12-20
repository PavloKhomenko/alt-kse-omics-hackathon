# giab-homopolymer-transfer Specification

## Purpose

Assess whether ALT homopolymer instability transfers to a public reference specimen and measure prediction quality on held-out amplicons.

## Requirements

### Requirement: Bounded external access
The opt-in pilot SHALL record donor, run, benchmark version, source identity, checksums for cached inputs, byte and time budgets, actual cost and completion status. It SHALL isolate external data from ALT outputs and support offline reporting.

#### Scenario: Interrupted or unsupported indexed access
- **WHEN** a BAM range is ignored, a resource changes or a budget is exhausted
- **THEN** the pilot stops without full-file fallback, marks incomplete intervals and withholds external panel metrics

#### Scenario: Cached report
- **WHEN** network access is disabled after aggregation
- **THEN** the report reproduces the recorded measurements and limitations from local summaries alone

### Requirement: Comparable locus inventory
The report SHALL account once for every ALT interval, with QC, reference compatibility, benchmark eligibility, depth, rejection evidence and exclusion reasons where available. Eligible intervals MUST have matching reference sequence, full confidence containment including both three-base flanks, no conflicting or ambiguous benchmark genotype, ALT usable status, at least 100 counted external reads and at least 25 per strand.

#### Scenario: Boundary conflict
- **WHEN** the run is contained but a flank falls outside the confidence interval or intersects a benchmark variant
- **THEN** the locus is excluded with the specific reason and no instability assigned

#### Scenario: Depth boundary
- **WHEN** otherwise eligible sites have 75/25, 76/24 and 74/25 counted reads by strand
- **THEN** only the first contributes a measured non-reference fraction and zero supporting alternatives there produces zero instability

### Requirement: Transfer interpretation
The Ukrainian report SHALL compare eligible external non-reference fractions with available tumor and blood medians separately, report denominators by length and discuss the six ALT G×4 outliers and two eight-mer amplicons. It SHALL separate shared-locus agreement from unseen-amplicon prediction and disclose platform, alignment and single-donor limitations.

#### Scenario: Missing group estimate
- **WHEN** blood has no measured median for a tumor-comparable locus
- **THEN** the tumor comparison remains available and the blood denominator excludes the locus

### Requirement: Leakage-resistant evaluation
The evaluation SHALL publish five reproducible ALT folds with disjoint amplicons, a training-only length baseline and separate ALT and eligible HG002 scores. Optional frozen sequence-only predictions SHALL include verifiable fold provenance. Comparisons SHALL use identical loci, MAE in percentage points, Spearman correlation and paired uncertainty estimates resampling entire amplicons. External and synthetic observations MUST remain outside model fitting and tuning.

#### Scenario: Invalid predictions
- **WHEN** a prediction duplicates a locus, lacks fold evidence or uses a held-out amplicon in training
- **THEN** the comparison rejects that submission and retains the independent baseline

#### Scenario: Sparse support
- **WHEN** a length is absent in training or a rank vector is constant
- **THEN** extrapolated predictions are flagged and undefined correlations are reported as unavailable

#### Scenario: Synthetic checks
- **WHEN** controlled null, length-only, tied or missing observations are evaluated
- **THEN** their checks are reported separately and real cohort denominators remain unchanged
