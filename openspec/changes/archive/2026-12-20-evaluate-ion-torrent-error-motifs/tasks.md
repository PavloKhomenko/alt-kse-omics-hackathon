## 0. HG002 technical repeats

- [x] 0.1 Freeze the off-panel cohort and retrieve verified indexed ranges for three additional runs.
- [x] 0.2 Measure all four runs and test coverage, missing values and recurrence boundaries.
- [x] 0.3 Compare paired ranks and repeat rates, then summarize complete recurrence by motif and base.

## 1. Inputs and motif matching

- [x] 1.1 Add an offline entry point with table checksum verification, source provenance, unique interval joins and frozen cohort checks.
- [x] 1.2 Implement anchored matching in both orientations and emit per-table counts. Document differences from Torrent Suite scoring.
- [x] 1.3 Test duplicate patterns, wildcards, multi-digit lengths, reverse and bilateral hits, malformed data, missing context and checksum failures.

## 2. Ranking and sensitivity

- [x] 2.1 Reproduce the short10 sequence baseline and constant control on the frozen folds. Verify all 295 predictions, six positives, three baseline hits and amplicon isolation.
- [x] 2.2 Add motif-only and combined strategies per table. Save scores, inclusion weights, pooled and per-fold metrics, the G-only rule and within-G4 results.
- [x] 2.3 Repeat paired comparisons on the same 20 regroupings as short10 and summarize changes in hits and positive amplicon coverage.
- [x] 2.4 Test tie allocation, row-order invariance of metrics, fixed budgets, training-only fitting and exclusion of strand measurements from predictors.

## 3. Interpretation and verification

- [x] 3.1 Join tumor deletion statistics after scoring. Test direction, ties, missing data and ambiguous matches. Summarize below-threshold sites and unmatched background.
- [x] 3.2 Generate results/motifs with provenance, machine-readable outputs and a Ukrainian report covering gains, losses, false alarms, both TP53 sites, PTEN, KDR, STK11, PDGFRA and interpretation limits.
- [x] 3.3 Document local table acquisition and reproduction in README. Run the full tests and repeat the analysis, verifying deterministic results and unchanged prior inputs and outputs without accessing HG005.
