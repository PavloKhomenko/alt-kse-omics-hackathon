## Why

The hackathon asks which sequence contexts predict instability on a new panel. The current length baseline scores 1.63 percentage points MAE on 421 ALT loci but leaves large errors at several short repeats, and the repository has no trained context model.

## What Changes

- Own the complete ML workflow from design-time feature extraction to fitted models, evaluation, inference and interpretation. No teammate prediction file is required.
- Compare Ridge, Random Forest and Gradient Boosting against length alone on the existing five held-out amplicon folds. Test direct prediction and correction of the length baseline.
- Quantify the contribution of flanking sequence and panel geometry, uncertainty in model differences and failures on short G runs and sparse long repeats.
- Evaluate sequence-only predictions retrospectively on HG002. Reserve HG005 for a future independent check after model selection.
- Deliver an executed Ukrainian notebook, reusable predictions, a fitted estimator and a reproducible scoring command for proposed panel intervals.

## Capabilities

### New Capabilities

- `homopolymer-noise-models` — train, evaluate and interpret pre-sequencing predictions of homopolymer instability.

### Modified Capabilities

None. The GIAB pilot remains a read-only input.

## Impact

Add scikit-learn to environment.yml, ML scripts and tests, results/ml, notebooks/04_ml_noise_prediction.ipynb and README instructions. Store fitted artifacts locally under work/ml. Preserve existing classification, QC, GIAB hashes and frozen folds. No additional sequencing downloads.
