# external-panel-transfer Specification

## Purpose

Measure whether an external Ion panel supports the same strand and genotype comparisons as ALT.

## Requirements

### Requirement: Reproducible pilot
The workflow SHALL record run and sample identifiers, verify FASTQ checksums and report observed coverage of all 448 ALT sites before expanding the pilot.

#### Scenario: Insufficient overlap
- **WHEN** the fixed eight-run pilot fails the coverage gate
- **THEN** the report states why and no further runs are downloaded

### Requirement: Interpretable transfer
The workflow SHALL report signed strand differences, phasing availability for nine hits, a paired RET comparison and frozen ranking performance with denominators and missingness.

#### Scenario: No spanning reads
- **WHEN** a marker and repeat lack usable shared reads
- **THEN** the pairing is unavailable and contributes no zero to the effect estimate

#### Scenario: Sufficient overlap
- **WHEN** the coverage gate passes
- **THEN** include the complete eligible series and disclose pilot membership, repeated samples and limitations without refitting
