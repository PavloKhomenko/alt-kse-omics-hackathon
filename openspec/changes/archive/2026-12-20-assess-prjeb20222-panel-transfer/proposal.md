## Why

Only RET among nine asymmetric ALT four-mers had enough informative samples for a within-sample comparison. PRJEB20222 provides a separate Ion PGM panel to check coverage, recurrence and SNP-associated errors.

## What Changes

- Audit ENA metadata and pilot eight runs before scaling on coverage alone.
- Compare the nine loci, RET rs1800861 and additional phaseable markers. Evaluate frozen scores on eligible overlapping four-mers.
- Publish reproducible aggregates and limitations for the presentation.

## Capabilities

### New Capabilities

- `external-panel-transfer` — gated evaluation of PRJEB20222 against fixed ALT targets.

### Modified Capabilities

None.

## Impact

New scripts, tests and results/prjeb20222. Cache FASTQ and alignments in work/prjeb20222. Existing ALT and GIAB outputs stay unchanged.
