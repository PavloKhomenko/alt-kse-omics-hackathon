## 1. Cohort and feature contract

- [ ] 1.1 Validate four-run coverage, identifiers and context consistency. Reproduce 964 sites, 902 complete and 111 recurrent with tests for duplicates, missing rows and threshold boundaries.
- [ ] 1.2 Derive the shared design features for HG002 and ALT from allowed columns. Test parity with ALT features and reject outcome or coverage predictors.

## 2. HG002 prediction

- [ ] 2.1 Implement the five prespecified strategies with 19 held chromosomes. Export per-site scores and verify isolation by altering held-out labels in tests.
- [ ] 2.2 Report paired regional AP differences, bootstrap interval, per-base metrics and pooled top-20 with tie and empty-stratum tests.
- [ ] 2.3 Repeat four run omissions and assess incomplete cases. Reconcile the 6 known positive, 43 known negative and 13 ambiguous incomplete loci.
- [ ] 2.4 Record the HG002 decision, refit on complete data, freeze configuration and hashes, and test that altered inputs invalidate transfer.

## 3. Retrospective ALT comparison and interpretation

- [ ] 3.1 Score the 295 ALT loci before joining outcomes. Verify M1 and GGGG baselines and save ranks, inclusion weights and changes for all six positives.
- [ ] 3.2 Write the Ukrainian report and roadmap decision record, including uncertainty, failed cases and one next question. Document offline reproduction in README.
- [ ] 3.3 Run tests and deterministic replay. Verify unchanged prior artifacts and no access to HG005.
