## MODIFIED Requirements

### Requirement: Reproducible comparison and interpretation
The evaluation SHALL compare the baseline and depth-aware noise assessments on the same held-out observations with verified replicates kept together. It SHALL document threshold sensitivity, disagreements, and the effect of missing evidence, using measured case studies and labeled synthetic controls where available. For each observation passing any of the 3, 4, 5, 6 or 8 percentage point margins it SHALL show the decision at every margin alongside the primary label and model assessment.

#### Scenario: Representative cases are reviewed
- **WHEN** the evaluation report is run
- **THEN** it shows the evidence and decisions for the one-strand artifacts, blood PTEN, and tumor NOTCH1, and describes observed concordance separately from any measured synthetic-control performance

#### Scenario: Borderline candidate
- **WHEN** the current B340 PIK3CA deletion passes at five points and fails at six
- **THEN** both decisions are visible without changing the saved primary label

## ADDED Requirements

### Requirement: Biological evidence and follow-up
The report SHALL explain the observed evidence, competing interpretations and useful follow-up for recurrent ATM, blood PTEN, tumor NOTCH1 and all tumor candidates. It SHALL distinguish missing or filtered population evidence from a measured zero frequency and keep conclusions consistent across notebooks and README.

#### Scenario: Unresolved origin
- **WHEN** no verified matched normal is available for B340
- **THEN** the report describes the candidate cluster as unresolved, explains what verified normal evidence could clarify and avoids claims of confirmed somatic origin

### Requirement: Blood cohort comparison
For each somatic candidate the evaluation SHALL report exact interval and length, pooled and strand counts, depths and fractions for the tumor and every blood sample with at least 100 counted reads. It SHALL report descending pooled fraction ranks with ties sharing the same rank, eligible sample count and flags for strand depth below 25.

#### Scenario: Covered zero and missing coverage
- **WHEN** a blood sample has 100 counted reads and zero supporting reads and another has 99 counted reads
- **THEN** the first contributes zero to the ranked distribution, the second is excluded and any zero-depth strand fraction is unavailable

#### Scenario: Shared sample index
- **WHEN** B340 and VP_3434 share index 018
- **THEN** the report shows VP_3434 in cohort context and explains that index reuse and observed ranks alone cannot establish pairing, contamination or shared batch
