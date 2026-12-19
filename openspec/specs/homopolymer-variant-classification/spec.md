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
The evaluation SHALL compare the baseline and depth-aware noise assessments on the same held-out observations with replicates kept together. It SHALL document threshold sensitivity, disagreements, and the effect of missing evidence, using measured case studies and labeled synthetic controls where available.

#### Scenario: Representative cases are reviewed
- **WHEN** the evaluation report is run
- **THEN** it shows the evidence and decisions for the one-strand artifacts, blood PTEN, and tumor NOTCH1, and describes observed concordance separately from any measured synthetic-control performance
