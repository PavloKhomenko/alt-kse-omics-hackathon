# alt-alignment-sensitivity Specification

## Purpose

Measure directional deletion sensitivity to alignment choices on the frozen ALT G4 panel.

## Requirements

### Requirement: Paired alignments
The workflow SHALL compare two aligners on identical input sequences and reference windows and reconcile the genomic baseline.

#### Scenario: An observation is filtered
- **WHEN** a read is counted by only one arm
- **THEN** retain its exclusion reason and count it outside shared-read changes

### Requirement: Directional evidence
The report SHALL separate selection from changed lengths for cases and controls in each cohort.

#### Scenario: Sparse support
- **WHEN** no sample meets the paired depth threshold
- **THEN** leave the directional estimate missing and report support
