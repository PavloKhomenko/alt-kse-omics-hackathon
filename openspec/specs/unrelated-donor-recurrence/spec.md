# unrelated-donor-recurrence Specification

## Purpose

Determine whether unrelated public donor data support a comparable four-run recurrence test.

## Requirements

### Requirement: Traceable run qualification
The study SHALL document donor and library identity, assay, reference, benchmark, access cost, duplicate checks and the disposition of each candidate before outcome analysis.

#### Scenario: Multiple exports
- **WHEN** two files represent one instrument run
- **THEN** count that run once even when formats or alignments differ

#### Scenario: Incompatible records
- **WHEN** donor identity, comparable preparation or independent run identity cannot be established
- **THEN** exclude the unresolved records and state what evidence is missing

### Requirement: Conditional replication
The workflow SHALL preserve all prior results and HG005, and evaluate only a locked compatible quartet with the frozen HG002 rankings and original three-of-four endpoint.

#### Scenario: Qualified donor
- **WHEN** a quartet qualifies and sufficient matched observations are available
- **THEN** report paired regional evidence, all controls, top-20 yield, exclusions and a decision without refitting

#### Scenario: Insufficient evidence
- **WHEN** no quartet qualifies or matched metrics cannot be estimated
- **THEN** publish the evidence gap and withhold a replication verdict
