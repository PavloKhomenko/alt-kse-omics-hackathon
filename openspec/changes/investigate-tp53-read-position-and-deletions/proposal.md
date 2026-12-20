## Why

Three TP53 G4 runs share CAGGGGCC within one ALT amplicon. The first retained strong deletion asymmetry on PRJEB20222, the second weakened and the third provides a lower-asymmetry comparison. Existing site medians cannot tell whether losses cluster on the same reads or vary with distance from the sequenced end.

## What Changes

- Compare the three sites on identical reads, preserving strand and sample in ALT tumor, ALT blood and PRJEB20222.
- Measure whether the same site is more often shortened farther from the 5′ end when read starts vary.
- Estimate whether a one-base loss at an earlier run predicts another loss downstream, with explicit controls for shared read geometry.
- Document the evidence, untestable contrasts and limits of the literature in Ukrainian.

## Capabilities

### New Capabilities

- `tp53-read-analysis` — within-read comparisons of homopolymer positions and joint deletions.

### Modified Capabilities

None.

## Impact

Add an opt-in local analysis and aggregate report using existing alignments. Preserve the frozen model, classification, previous results and GIAB holdouts.
