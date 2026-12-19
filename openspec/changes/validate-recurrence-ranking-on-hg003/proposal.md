## Why

The frozen HG002 combined score improved regional AP over base prevalence by 0.038 and found four ALT positives in 20 reviews. Testing the same predictions on HG003 can separate recurrence across related donors from effects specific to one preparation.

## What Changes

- Freeze archived chromosome-held-out predictions and compare them with four HG003 technical runs at matched loci.
- Apply donor-specific genotype and coverage checks, then evaluate ranking and paired recurrence with explicit denominators.
- Report the limits of within-family transfer and whether to pursue an unrelated donor.

## Capabilities

### New Capabilities

- `hg003-recurrence-transfer` evaluates fixed scores across related donors under matched QC.

### Modified Capabilities

None.

## Impact

Add opt-in indexed retrieval, offline tests and a Ukrainian report in results/hg003. Preserve the frozen HG002 implementation and results. Keep HG005 unopened.
