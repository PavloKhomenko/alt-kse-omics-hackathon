# two-cohort-rules Specification

## Purpose

Judge homopolymer length alleles inside the tumor and blood cohorts separately, then compare the cohorts and public
prostate cancer data to tell recurrent machine error from possible cancer mutations.

## Requirements

### Requirement: Cohorts are judged separately
The step SHALL compute outliers, noisy samples and backgrounds for tumor and blood separately, and SHALL NOT use blood to veto or support a single tumor allele.

#### Scenario: Tumor allele also raised in blood
- **WHEN** B340 ALK C×6 −1 (15.5%, balanced strands) is also raised in blood sample VP_3434
- **THEN** its step-1 label is `somatic_candidate` with `low` confidence for `noisy_sample` only

### Requirement: Cancer or machine per allele
For every non-reference allele at a usable site the step SHALL report both cohorts' medians, carriers and detection limits, the number of distinct public prostate cancer patients with exactly that length change, the binomial p of our tumor carriers at the highest single-study rate, and a verdict `machine_shared`, `machine_tumor_run`, `machine_blood_run`, `possible_cancer` or `background`.

#### Scenario: Recurrent artifact present in both cohorts
- **WHEN** ATM chr11:108204734 T×8 −1 is read
- **THEN** its verdict is `machine_shared`

#### Scenario: Tumor-only allele far too common for prostate cancer
- **WHEN** KRAS chr12:25378614 T×4 −1 (19 of 38 tumors carry it, blood median below 0.5%, no catalogue patients) is read
- **THEN** its verdict is `machine_tumor_run`

### Requirement: Offline and reproducible
`two_cohort_rules.py` SHALL run offline from committed tables, run assert-based self-checks first, and write byte-identical outputs on re-run. Only `fetch_prostate_catalog.py` uses the network, and it SHALL send only gene names.

#### Scenario: Offline re-run
- **WHEN** `two_cohort_rules.py` is run twice on the same committed tables without network access
- **THEN** its self-checks pass first and both runs write byte-identical outputs
