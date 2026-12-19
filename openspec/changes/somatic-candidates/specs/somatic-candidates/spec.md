## Purpose

Finds tumor homopolymer alleles that stand out against the rest of the tumor cohort and records, for each, the evidence
that argues for or against a real somatic mutation, so the classification of noise vs germline vs somatic is explicit.

## ADDED Requirements

### Requirement: Tumor outliers against the tumor cohort
The step SHALL compute, per site × observed non-reference length, the median and scaled MAD (floor 0.5%) of the allele
fraction over all tumor samples with at least 100 counted reads, absent alleles counted as 0, and SHALL report a tumor
allele as an outlier when its robust z ≥ 5, it is ≥ 5 percentage points above the median and it has ≥ 10 reads.

#### Scenario: All-zero background
- **WHEN** 37 tumors have 0% of an allele and one has 20%
- **THEN** the robust SD is the 0.5% floor and the allele is an outlier if it has at least 10 reads

### Requirement: Evidence per outlier
Each outlier SHALL carry: number of patients with the same outlier (replicates counted once), number of blood samples
where the allele is present (z ≥ 3 and ≥ 2 points above the blood median), whether the technical replicate shows it,
the strand-test status, the site's QC status and flags, and the sample's QC flags.

#### Scenario: Not reproduced in replicate
- **WHEN** an allele is an outlier in B355 and not present in B355_2
- **THEN** its reasons include `not_replicated`

### Requirement: Verdict
Each outlier SHALL get exactly one verdict: `noise` if it has any of excluded site, strand-biased, present in blood, not
replicated; else `recurrent` if more than 3 patients carry it; else `low_confidence` if it has any of strand untestable,
noisy sample, sample QC flag, site flag; else `candidate`.

#### Scenario: Recurrent with only soft reasons
- **WHEN** an allele is an outlier in 5 patients, strand untestable, absent from blood
- **THEN** its verdict is `recurrent`

### Requirement: Per-sample noise profile
The step SHALL write, per tumor, the number of lax outliers over usable sites, split into deletions and insertions,
the strand-biased share and read count, and SHALL mark a sample noisy when its count is at least 20 and at least 5×
the cohort median.

#### Scenario: One bad library
- **WHEN** one tumor has 59 lax outliers and the cohort median is 2
- **THEN** that tumor is marked noisy and its outliers carry `noisy_sample`

### Requirement: Reproducible and checkable
One command, deterministic outputs (`hp_somatic_candidates.tsv`, `hp_sample_noise.tsv`, `somatic_candidates_report.md`),
and a self-check of the verdict rules and robust z before any table is read.

#### Scenario: Re-run
- **WHEN** the step runs twice on the same inputs
- **THEN** all three outputs are byte-identical
