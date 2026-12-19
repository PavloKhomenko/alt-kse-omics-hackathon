## Why

ALT has 421 usable loci across 190 amplicons, including only two amplicons carrying all four usable eight-base runs. Public HG002 Ion Proton data can test whether the same loci remain unstable under a different assay, provided the external reads and reference genotype support comparison.

## What Changes

- **P0** Run a bounded pilot using HG002 SRR1767406 and a versioned GIAB benchmark. Account for all ALT intervals from reference compatibility through measured depth, including exclusions and unknowns.
- **P0** Compare retained-read instability at eligible loci with ALT tumor and blood separately. Explain the short G×4 outliers and long-run limitations in Ukrainian.
- **P1** Evaluate a length baseline and optional frozen teammate predictions on identical eligible loci with amplicon holdout. Add group resampling and synthetic controls to check the evaluation.
- Keep the external observations out of training and preserve the existing ALT pipeline.

## Capabilities

### New Capabilities

- `giab-homopolymer-transfer` — reproducible external feasibility, cross-assay agreement and grouped prediction checks.

### Modified Capabilities

None.

## Impact

Add an isolated pilot under scripts, a local work/giab cache, aggregate results under results/giab, an offline report and README instructions. Reuse existing reference and read interpretation conventions. No changes to the teammate's model, clinical labels, existing outputs or raw sample directories. Full exome ingestion and training augmentation remain future decisions.
