# homopolymer-variant-classification Specification

## Purpose

Classify observed homopolymer length changes and expose the evidence for technical noise and likely biological origin.

## Requirements

### Requirement: Reviewable per-allele output
The classifier SHALL produce one deterministic row per input sample and observed non-reference length. Each row SHALL record the locus, read counts and depths by strand, quality flags, background evidence, noise assessment, origin evidence, final label, and reasons. Labels SHALL be `noise`, `likely_germline`, `somatic_candidate`, or `uncertain`.

#### Scenario: An excluded observation remains visible
- **WHEN** a non-reference length is observed at a site excluded by site QC
- **THEN** the classifier retains the row, assigns `uncertain`, and records the exclusion reason

### Requirement: Comparable cohort background
Noise assessment SHALL use the same group, site, observed length, and strand as the assessed read counts. The background SHALL exclude the target sample and known technical replicates of that sample. A covered sample without supporting reads SHALL contribute a measured zero. Missing coverage or insufficient controls SHALL be recorded as unavailable.

#### Scenario: Evidence matches a recurrent strand artifact
- **WHEN** the alternative counts follow a recurrent group pattern concentrated on one strand with adequate coverage
- **THEN** the classifier can assign `noise` and records the strand-specific evidence

#### Scenario: Strand evidence is missing
- **WHEN** the observation lacks enough coverage for the strand comparison and its available evidence cannot support a confident result
- **THEN** the classifier assigns `uncertain` and identifies the missing evidence

### Requirement: Origin evidence and pairing
Origin assessment SHALL follow noise assessment and report the evidence that supports an origin label. The classifier SHALL use matched-normal evidence only for verified tumor–blood pairs with adequate locus coverage. Without a verified informative pair, a tumor observation with convincing excess over technical background SHALL remain a candidate when evidence supports a somatic interpretation or `uncertain` when competing explanations remain plausible.

#### Scenario: A different blood sample contains the allele
- **WHEN** the same allele appears in an unpaired blood sample
- **THEN** the classifier does not treat that observation as the tumor donor's normal genotype

#### Scenario: Verified normal lacks sufficient depth
- **WHEN** a verified paired blood sample has insufficient reading depth at the locus
- **THEN** the classifier records that matched-normal evidence is unavailable

### Requirement: Population annotation is allele specific
The classifier SHALL annotate shortlisted alleles with the population resource version and lookup status. Matching SHALL use normalized chromosome, position, reference and alternate alleles on the same reference build. For a match it SHALL report allele frequency and available allele counts. It SHALL distinguish absent records, unavailable lookups and alleles outside the shortlist.

#### Scenario: No normalized record is returned
- **WHEN** an exact lookup completes without a matching allele record
- **THEN** the output records absence without assigning a zero frequency or concluding somatic origin from absence alone

### Requirement: Reproducible comparison and interpretation
The evaluation SHALL compare the baseline and depth-aware noise assessments on the same held-out observations with verified replicates kept together. It SHALL document threshold sensitivity, disagreements, and the effect of missing evidence, using measured case studies and labeled synthetic controls where available. For each observation passing any of the 3, 4, 5, 6 or 8 percentage point margins it SHALL show the decision at every margin alongside the primary label and model assessment.

#### Scenario: Representative cases are reviewed
- **WHEN** the evaluation report is run
- **THEN** it shows the evidence and decisions for the one-strand artifacts, blood PTEN, and tumor NOTCH1, and describes observed concordance separately from any measured synthetic-control performance

#### Scenario: Borderline candidate
- **WHEN** the current B340 PIK3CA deletion passes at five points and fails at six
- **THEN** both decisions are visible without changing the saved primary label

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
