# ion-error-mechanisms Specification

## Purpose

Connect sequencing artifact hypotheses to reproducible read and motif evidence on ALT.

## Requirements

### Requirement: Traceable evidence
The project SHALL document source links, application status, limits and follow-up priorities.

#### Scenario: Literature analogy
- **WHEN** a paper reports a TP53 poly-G artifact without confirmed coordinate equivalence
- **THEN** label the comparison as an analogy

### Requirement: Directional read evidence
The analysis SHALL reproduce archived counts and compare 5′ read offsets, insertions and deletions across cohorts and G4 controls without conflating direction and position.

#### Scenario: Reverse read
- **WHEN** a reverse read spans the run
- **THEN** compute offset from the high-coordinate anchor in original read orientation

#### Scenario: Poor support
- **WHEN** reads lack comparable offsets
- **THEN** report the gap without attributing asymmetry to position

### Requirement: Technology-specific checks
The report SHALL compare available vendor scores with motif counts, document method limitations and distinguish measured flow metadata from assumptions.

#### Scenario: Missing flow information
- **WHEN** ALT lacks flow tags
- **THEN** do not substitute GIAB flow order for ALT or infer raw signal from base positions
