## Purpose

Test reproducibility of orientation effects across controls and sampling choices.

## ADDED Requirements

### Requirement: Comparable controls
The analysis SHALL compare one-base deletions and insertions in both complementary base pairs at fixed eligibility.

#### Scenario: Reference inversion
- **WHEN** strand counts and complementary bases swap
- **THEN** the signed pyrimidine excess stays the same

### Requirement: Sensitivity and uncertainty
The report SHALL show coverage, offset strata, omissions, window bootstrap intervals and donor-specific decisions.

#### Scenario: An empty selected group
- **WHEN** no eligible observation reaches the cutoff
- **THEN** leave the fraction undefined and withhold a positive decision for required checks
