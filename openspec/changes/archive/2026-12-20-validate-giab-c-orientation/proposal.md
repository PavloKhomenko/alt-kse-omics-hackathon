## Why

On ALT, one-base deletions were more frequent in the expected CCCC read orientation in 23/24 blood and 7/8 tumor C/G four-mers with absolute directional differences of at least 10 percentage points. KDR was the sole opposite case in both cohorts. The pattern was discovered after inspecting ALT. The tumor subset lacks selected reference C sites.

## What Changes

- Check the same directional hypothesis on frozen off-panel GIAB sites in HG002 and HG003, retaining reference C and G strata.
- Recount one-base deletions from verified archived read ranges and audit coverage, repeatability and direction.
- Report evidence and limitations in Ukrainian before deciding whether to normalize sequence features for ML.

## Capabilities

### New Capabilities

- `giab-c-orientation`: reproducible cross-donor evaluation of directional one-base deletions in C/G four-mers.

### Modified Capabilities

None.

## Impact

Add isolated analysis, tests and aggregate results. Preserve previous ALT and GIAB results, models and the HG005 holdout.
