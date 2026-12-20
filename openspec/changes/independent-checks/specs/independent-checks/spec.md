## ADDED Requirements

### Requirement: MSI-like score per sample
`msi_score.py` SHALL score each sample against the other samples of its own cohort, flag samples at least 3 robust SD above the cohort median score, report the deletion share and both-strand share of unstable sites, and test whether scores follow the barcode across the two runs.

#### Scenario: Noisy barcode in both runs
- **WHEN** the scores are computed
- **THEN** IonXpress_018 (B340 in the tumor run, VP_3434 in the blood run) is flagged in both cohorts and labelled technical because the same barcode is flagged in the other run

#### Scenario: Flagged without barcode partner
- **WHEN** a flagged tumor's barcode is not flagged in the other run and its unstable sites are not mostly deletions on both strands
- **THEN** its label is `unclear`, not technical

### Requirement: Public co-occurrence reference
`catalog_cooccurrence.py` SHALL merge the same person across the public studies, test with a seeded shuffle whether homopolymer mutations cluster in people, and compare repair signs (MSI-high, truncated MLH1/MSH2/MSH6/PMS2, TMB ≥ 10) between people with 0, 1 and 2+ hits. Only study names and these 4 gene names are sent.

#### Scenario: Clustering explained by repair
- **WHEN** the people with a repair sign are removed
- **THEN** the shuffle test is repeated on the rest and reported

### Requirement: Measured detection limit
`spike_in.py` SHALL plant each catalogue homopolymer allele (>= 2 patients, usable site) into every eligible sample at 1–50% of reads by moving real reads to the mutant length, and judge it with the step-1 rules of `two_cohort_rules.py` unchanged.

#### Scenario: Planted mutation well above the noise
- **WHEN** a known mutation is planted at 15% or more into a tumor
- **THEN** it is found in every tumor

### Requirement: MSI on excess over the machine
`pooled_msi.py` and `msi_score.py` SHALL judge deletions only as the excess over the leave-one-out cohort rate at the same site, because the machine itself misreads mostly as deletions.

#### Scenario: Noisy barcode
- **WHEN** B340's long A/T runs are pooled
- **THEN** it is not MSI-like, and its extra deletions are on one strand

### Requirement: Offline and reproducible
`msi_score.py` SHALL run an assert-based self-check first and write byte-identical outputs on re-run.
