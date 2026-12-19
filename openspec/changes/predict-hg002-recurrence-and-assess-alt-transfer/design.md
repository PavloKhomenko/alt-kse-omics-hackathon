## Context

The four HG002 technical runs share preparation. The available regions were selected near panel genes using coverage in the first run. All 19 chromosomes represented among complete sites have positives. ALT outcomes have already informed earlier analyses. The retrospective comparison cannot establish independent generalization.

## Goals / Non-Goals

Measure the incremental ranking value of design features and decide whether another donor is worth testing. Exclude new data downloads, tuning on ALT, production changes, somatic classification and HG005 access.

## Decisions

1. Rebuild labels from results/motifs/runs.tsv and reconcile with the HiQ slice of recurrence.tsv. Require exactly four unique measurements per genomic interval. Apply existing coverage filters and count an event at ≥10% non-reference length. Use 902 complete loci with ≥3 events defining a positive. Ignore the duplicated representation across motif tables. Use only base, ten-base flanks and Hi-Q reference counts for feature derivation.
2. Hold out one chromosome at a time. This isolates nearby repeats and avoids mistaking cached window IDs for amplicons. Fit encoders and scaling on training chromosomes alone. Compare a constant, training prevalence by base with global fallback, maximum directional Hi-Q count, sequence-only logistic regression and the same regression with forward and reverse counts. Use existing SEQUENCE features, L2 regularization with C=1, no class weighting and no tuning. The combined regression versus base prevalence is the single primary contrast. The sequence-only comparison isolates the extra contribution of motif counts.
3. Average within-chromosome differences in average precision (AP) with equal chromosome weights. Show individual differences, positive region count, and a descriptive 95% interval from 2,000 paired chromosome resamples of fixed predictions with seed 2026. Omit AP for strata without positives and report omissions. Add pooled AP, per-base comparisons and expected hits in 20 slots with fractional cutoff ties. Pooled scores may differ in scale between folds.
4. Repeat fitting and evaluation after omitting each run (≥2 of 3 on the fixed 902). For coverage sensitivity, score all 964 with the original held-chromosome fits. Add identifiable incomplete outcomes using observed event count as the minimum and observed plus missing as the maximum. Evaluate the remaining ambiguous cases under both assignments as scenarios. Report prevalence each time.
5. Call the HG002 result promising if the primary mean difference is positive, at least 10 of 19 chromosomes improve, and the mean difference stays positive in each run omission and the identifiable-case analysis. This is an exploration rule. Report uncertainty even when it passes. Refit the prespecified models on complete HG002 data only, freeze features, parameters, input hashes and the decision, then score the 295 ALT four-mers before joining outcomes. Always report the retrospective check, including negative results.
6. Compare against existing ALT held-out M1 and GGGG rankings at 20 slots. Use ALT tumor median ≥10% as the ALT label. Report AP and per-site changes in inclusion weight. Advance the combined score to an independent donor experiment only if the HG002 rule passes and it beats both ALT controls on expected hits. Otherwise document where gains disappear and retain current controls. Do not compare recurrence scores with ALT fractions as absolute errors.

## Risks / Trade-offs

- Regional coverage and one donor limit generality. Keep the 62 incomplete loci visible.
- Six ALT positives make ties and isolated cases influential. Show gains and losses for all six and identify their amplicons.
- Inputs contain observed outcomes. Project explicit design columns before fitting and test invariance to held-out label perturbations.
