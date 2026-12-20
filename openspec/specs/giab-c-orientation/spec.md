# giab-c-orientation Specification

## Purpose

Evaluate whether the ALT excess of directional deletions in CCCC-oriented reads recurs across external GIAB runs.

## Requirements

### Requirement: Verified one-base deletions
The analysis SHALL use verified donor-specific reference genotypes and strand depths on frozen off-panel loci, reconcile total and non-reference counts with archived data and count observed length three separately.

#### Scenario: Insufficient inputs
- **WHEN** a run lacks verified sequence evidence or eligible coverage
- **THEN** record the exclusion, omit the incomplete locus from the paired primary analysis and never substitute all non-reference counts for one-base deletions

### Requirement: Orientation-aware comparison
The analysis SHALL report C-oriented minus G-oriented one-base deletion rates by donor, reference base and locus with explicit signs, ties, denominators and threshold sensitivity.

#### Scenario: Reverse-complement equivalence
- **WHEN** reference G is replaced with C and forward and reverse counts are exchanged
- **THEN** the normalized difference remains identical

#### Scenario: Missing stratum
- **WHEN** a reference stratum has no selected loci
- **THEN** report its fraction as unavailable and withhold a claim of consistency across both reference bases

#### Scenario: Shared loci
- **WHEN** a locus is eligible in both donors
- **THEN** show matched directional agreement separately from the two donor summaries without counting technical runs as biological replicates
