# hg003-recurrence-transfer Specification

## Purpose

Check whether fixed HG002 chromosome-held-out rankings prioritize recurrent instability in HG003.

## Requirements

### Requirement: Frozen predictions and donor isolation
The analysis SHALL pin all five archived rankings before observing HG003, verify four distinct HG003 runs and use HG003-specific reference genotypes and confidence regions.

#### Scenario: Wrong identity
- **WHEN** a benchmark supplies only HG002 genotypes or the pinned prediction hash changes
- **THEN** stop before evaluating transfer and report the mismatch

### Requirement: Matched recurrence assessment
The analysis SHALL preserve the complete 964-site audit trail, identify the subset eligible for both donors, and compute the three-of-four endpoint under the original coverage filters.

#### Scenario: Insufficient coverage
- **WHEN** one run has fewer than 25 counted reads on either strand
- **THEN** retain its exclusion reason and omit the locus from complete-case metrics

### Requirement: Reproducible ranking comparison
The analysis SHALL report paired regional AP differences, uncertainty, omitted strata, pooled top-20 results, paired donor outcomes and a follow-up decision without retraining or accessing HG005.

#### Scenario: No regional positives
- **WHEN** an eligible chromosome has no HG003 positives
- **THEN** report its denominator and omit it from the paired HG003 AP calculation

#### Scenario: Missing run
- **WHEN** a complete comparable four-run dataset cannot be obtained
- **THEN** record insufficient evidence and withhold the recurrence verdict
