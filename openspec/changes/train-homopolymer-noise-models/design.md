## Context

Use results/giab/folds.tsv as the immutable ALT split and tumor target. It contains 421 sites from 190 amplicons. The previous pilot observed 287 eligible HG002 sites, with length-baseline MAE of 1.668 points on the shared ALT sites and 7.501 on HG002. Those observations informed the design. Preserve the original pilot and its predictions exactly.

## Goals / Non-Goals

**Goals**

Predict the median fraction of retained tumor reads with non-reference length from information available during panel design. Determine whether sequence context improves ranking or absolute estimates for unseen amplicons. Provide a local scorer for research use.

**Non-Goals**

No mutation-origin classification, clinical accuracy claim, retraining on GIAB, new raw data downloads or use of HG005. Excluded loci lack reliable training labels. Modeling measurement failure is deferred.

## Decisions

1. **Feature contract.** Join warmup_homopolymers.tsv to the frozen split on hg19 half-open coordinates and amplicon, checking base, length, uniqueness and flank completeness. Use the two existing 10-base flanks. Compare length, length plus base, sequence (add adjacent bases, flank GC, Shannon entropy, same-base density and longest neighboring run), then sequence plus distance to the nearest amplicon edge. Derive geometry from the design, with no gene, coordinates, sample identity, depth, QC or allele statistics in the estimator. Use a positive column allowlist for both training and inference.
2. **Nested evaluation.** Preserve the five outer amplicon folds. Within each training partition use three grouped inner folds for preprocessing, feature-set choice, hyperparameters and model selection. Use a small deterministic grid, including Ridge penalties 1 and 10, 200-tree Random Forest with minimum leaf sizes 3 and 10, and 100-stage Gradient Boosting with depths 1 and 2, learning rate 0.05. Seed stochastic steps with 2026. Fit encoders and scalers inside each split. Check that holding out an amplicon also separates overlapping genomic feature windows across groups. Stop with diagnostic IDs on conflict.
3. **Targets.** Compare direct regression with adding a learned correction to the training median for each length. Recompute the median on each fit partition, including inner fits. For an unseen evaluation length use the nearest training length, shorter on ties, and flag the fallback. Fit residuals on training data only. Add the correction before clipping to [0,1] and scoring against observed instability. Check the frozen outer baseline to rounding precision.
4. **Selection.** Minimize pooled inner validation MAE, resolving exact ties by preferring the length baseline, then fewer features, then simpler estimators in the order above. Report per-family results and the selection procedure's outer predictions separately. Retain a sequence-only selection path for transfer. Fit the final scorer by repeating selection on all ALT data after evaluation. A baseline win is a valid outcome. The final refit cannot contribute to held-out scores.
5. **Interpretation.** Pool outer predictions once per locus. Report MAE in percentage points, RMSE, Spearman and Recall@20. For a boundary tie assign each tied locus its remaining slots divided by tie size. Use the sum of products of observed and predicted inclusion weights divided by 20. Report undefined metrics when support is inadequate. Estimate paired 95% MAE difference intervals with 1,000 seeded whole-amplicon bootstrap draws on fixed predictions. Compare feature blocks using identical folds and a fixed model family. Jointly permute related raw columns on held-out data, reporting variation by fold. Explain predictive associations without causal claims.
6. **Transfer and controls.** Freeze ALT predictions and configuration hashes before reading results/giab/intervals.tsv. Join reference-eligible measured rows by exact site. Score sequence-only outer predictions and baseline on the same ALT and HG002 subset. Treat this as retrospective. Keep synthetic null and length-only controls in tests. Include a deliberately leaked feature and an altered held-out target to detect selection leakage.
7. **Delivery.** Publish feature rows, out-of-fold predictions, split and selection provenance, metrics, ablations, importances and case errors under results/ml. Keep the fitted pipeline, baseline map and feature schema in work/ml with environment versions and checksums. Score proposed sites using the warm-up TSV schema without any measured labels. Reject malformed inputs and withhold numeric scores outside supported lengths or across primer boundaries. The executed Ukrainian notebook reads aggregate results offline.

## Risks / Trade-offs

- Six notable G×4 sites were selected using observed ALT outcomes → label them exploratory and show all six, including unavailable external values.
- Only two amplicons contain usable eight-mers → show both groups separately and flag sparse support. NPM1 T×13 and ERBB4 A×14 remain outside the training range.
- Nested comparisons may overfit this small panel → predeclare the grid, show fold variation and retain negative results.
- scikit-learn is absent locally → update the environment and record the actual tested version. Only load trusted locally generated model artifacts.

## Migration Plan

Run tests and reproduce the original length baseline first. Generate isolated ALT outputs, then run retrospective evaluation and execute the notebook from a clean kernel. Verify unchanged GIAB and ALT checksums. Removing ML-specific outputs and the local fitted pipeline leaves existing analyses runnable.
