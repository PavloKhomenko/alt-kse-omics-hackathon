# homopolymer-recurrence-prediction Specification

## Purpose

Estimate how well reference context ranks recurrently unstable four-mers across HG002 chromosomes and retrospectively assess transfer to ALT.

## Requirements

### Requirement: Reconstruct the frozen cohort
The offline analysis SHALL validate the interval and run grid, reproduce the coverage and event definitions and preserve missing measurements.

#### Scenario: Published inputs
- **WHEN** the four HG002 runs and reference contexts are loaded
- **THEN** there are 964 unique loci, 902 complete, 111 recurrent and 62 incomplete

#### Scenario: Invalid grid
- **WHEN** a run is duplicated, a coordinate lacks a run row or conflicting contexts occur
- **THEN** the analysis stops with an actionable diagnostic before publishing results

### Requirement: Isolate regions during prediction
The analysis SHALL hold out each chromosome in turn, use only reference-derived predictors and fit preprocessing and models on training chromosomes alone. It SHALL report the paired macro AP difference between combined context and training base prevalence, regional uncertainty, individual controls, pooled ranking and performance within each base.

#### Scenario: Held-out outcomes change
- **WHEN** outcomes on a held chromosome change while training data stay fixed
- **THEN** that chromosome’s scores remain identical and all its sites remain outside fitting

#### Scenario: A stratum lacks positives
- **WHEN** AP cannot be interpreted because no positive is present
- **THEN** report the omission and effective denominator

### Requirement: Test recurrence sensitivity
The analysis SHALL report changes in prevalence and paired performance for each two-of-three run omission and separate missing-coverage scenarios.

#### Scenario: Partial observations
- **WHEN** an incomplete locus already has three high observations or cannot reach three even with every missing observation high
- **THEN** include the identifiable outcome only in sensitivity analyses and show both assignments for unresolved loci

### Requirement: Freeze before retrospective transfer
The workflow SHALL freeze the HG002 decision and fitted configuration, score ALT without outcome access during inference and compare fixed rankings at the same budget. It SHALL preserve prior artifacts and leave HG005 unused.

#### Scenario: ALT review budget
- **WHEN** the archived ALT four-mers are evaluated
- **THEN** each strategy allocates exactly 20 slots across 295 sites with proportional cutoff ties and reports six positive-site weights, M1 hits of 3 and GGGG expected hits of 120/59

#### Scenario: Weak evidence
- **WHEN** the regional stability criteria fail or ALT does not beat both controls
- **THEN** the Ukrainian report retains existing controls, identifies the limitation and records a follow-up question without selecting another model on ALT
