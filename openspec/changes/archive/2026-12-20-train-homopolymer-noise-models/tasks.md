## 1. Establish training inputs

- [x] 1.1 Add scikit-learn to environment.yml, verify the runtime and record dependency versions, seeds and source checksums.
- [x] 1.2 Build the design-time feature table and schema. Check all 421 sites, 190 amplicons, flank lengths, interval uniqueness and group isolation including sequence windows.
- [x] 1.3 Test invalid inputs and forbidden features. Reproduce the frozen outer length baseline and 1.6313-point MAE within rounding tolerance.

## 2. Train and evaluate models

- [x] 2.1 Implement direct and residual regression for Ridge, Random Forest and Gradient Boosting. Test training-only medians and missing lengths.
- [x] 2.2 Implement grouped inner selection within the five fixed outer folds, including baseline tie-breaking and a sequence-only strategy. Test invariance to held-out label changes.
- [x] 2.3 Run all comparisons, save one held-out prediction per strategy and locus, and freeze split, configuration and prediction hashes.
- [x] 2.4 Compute pooled and stratified metrics, tie-aware Recall@20 and paired amplicon bootstrap intervals. Test tied scores, constant ranks, null and length-only controls.
- [x] 2.5 Measure feature-block ablations and held-out permutation importance on matched splits with fold variation.

## 3. Deliver the scorer and transfer analysis

- [x] 3.1 Select and refit the final pipeline on ALT, saving its versioned schema, training support, baseline map and checksum.
- [x] 3.2 Implement unlabeled scoring and test reload parity, malformed rows, edge crossings and unsupported T×13 and A×14 runs.
- [x] 3.3 Evaluate frozen sequence-only predictions retrospectively on 287 shared HG002 sites against the same ALT subset. Confirm original pilot hashes and keep HG005 unused.

## 4. Present and verify

- [x] 4.1 Create and execute the Ukrainian notebook covering model comparison, observed versus predicted values, context contributions, six G×4 outliers, both eight-mer amplicons and transfer limitations.
- [x] 4.2 Document training, scoring and offline reporting in README. Run tests and reproduce predictions with fixed seeds, confirming unchanged ALT and GIAB inputs.
