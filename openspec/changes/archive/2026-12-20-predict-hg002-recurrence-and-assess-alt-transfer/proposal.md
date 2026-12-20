## Why

In HG002, 111 of 902 complete four-mers repeatedly reached 10% instability. Hi-Q matches enriched for recurrence but did not improve the ALT top 20, so we need to measure the added value of context beyond the repeated base and check whether any gain carries over to ALT.

## What Changes

- Predict recurrent instability at unseen HG002 regions using design-time sequence features, with chromosome-level evaluation.
- Quantify sensitivity to run composition, missing coverage and repeated base.
- Freeze the HG002 analysis before a retrospective comparison on the existing 295 ALT four-mers at a fixed budget of 20 reviews.
- Record which result warrants the next experiment, including when a simpler baseline wins.

## Capabilities

### New Capabilities

- `homopolymer-recurrence-prediction` covers grouped recurrence prediction and frozen transfer ranking.

### Modified Capabilities

None.

## Impact

Add offline analysis, tests and a Ukrainian report under results/recurrence using the existing aggregates and Python environment. Update README and the roadmap decision record. Preserve existing predictions, variant classification and HG005.
