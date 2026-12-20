## Purpose

Distinguish read-position and same-read associations for three TP53 four-mers using existing panel data.

## ADDED Requirements

### Requirement: Matched observations
The analysis SHALL reconcile individual site counts with the archived ALT and PRJEB20222 counts and compare the three sites on shared primary reads separately by sample, cohort and strand.

#### Scenario: A read spans only two sites
- **WHEN** the third site fails the existing length classifier
- **THEN** retain the eligible pair, exclude that read from the triple and account for the missing call

#### Scenario: Counts disagree
- **WHEN** counts differ for the same inputs and filters
- **THEN** identify the affected strata and withhold comparisons until resolved

### Requirement: Orientation and position
The analysis SHALL report distances from the sequenced 5′ end and evaluate within-site distance contrasts only where starts vary sufficiently.

#### Scenario: Reverse alignment
- **WHEN** a reverse read spans all three G4 sites
- **THEN** order them by descending reference coordinate and treat CCCC as the sequenced orientation

#### Scenario: Fixed starts
- **WHEN** a sample and strand lack qualifying near and far groups for a site
- **THEN** report the distance contrast as unavailable and preserve its marginal rates

### Requirement: Joint deletion evidence
The analysis SHALL report ordered pair counts, conditional differences and expected joint events under within-stratum independence, with uncertainty and denominators.

#### Scenario: No upstream deletions
- **WHEN** an upstream deletion never occurs in a stratum
- **THEN** report the zero event count and leave the conditional effect unavailable

#### Scenario: Evidence is interpretable
- **WHEN** multiple samples support a contrast
- **THEN** summarize sample-level estimates separately by cohort and strand and distinguish associations from causal explanations
