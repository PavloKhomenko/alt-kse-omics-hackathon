# homopolymer-noise-models Specification

## Purpose

Predict homopolymer instability from panel design information and measure how well the predictions generalize to unseen amplicons.

## Requirements

### Requirement: Design-time features
The workflow SHALL produce one feature row per usable ALT locus using only reference run length, base, flanking sequence context and proposed amplicon geometry. It SHALL retain identifiers for joins and exclude them and all measured outcomes from model inputs.

#### Scenario: Feature inventory
- **WHEN** the current ALT inputs are processed
- **THEN** the workflow yields 421 unique loci across 190 amplicons and reports any conflicting or missing source rows as errors

#### Scenario: Leakage attempt
- **WHEN** a feature configuration requests observed depth, strand bias, QC, gene or coordinate identifiers
- **THEN** training rejects that configuration before fitting

### Requirement: Grouped model comparison
The workflow SHALL compare length medians, Ridge, Random Forest and Gradient Boosting on the same five frozen outer folds. Learned models SHALL cover direct instability and residual correction. All learned transformations, baseline estimates, model choices and tuning SHALL use training groups only, with grouped inner validation. Every evaluated strategy SHALL provide one held-out prediction per locus with fold and training provenance.

#### Scenario: Target isolation
- **WHEN** labels of one outer test fold are changed
- **THEN** the model choices, training medians and predictions for that fold remain unchanged

#### Scenario: Missing training length
- **WHEN** the test length is absent from training
- **THEN** the median baseline uses the nearest represented length with shorter length breaking ties, and the output flags extrapolation

#### Scenario: Baseline wins
- **WHEN** the length median has the lowest inner validation MAE or ties for best
- **THEN** the selection procedure retains it and reports the learned alternatives separately

### Requirement: Interpretable evaluation
The report SHALL show pooled held-out MAE in percentage points, RMSE, Spearman, tie-aware Recall@20, paired amplicon bootstrap intervals for MAE differences, error by length and fold, ablations and held-out permutation importance. Synthetic checks SHALL remain separate from real scores.

#### Scenario: Tied predictions
- **WHEN** predictions tie across the twentieth position and input rows are reordered
- **THEN** the expected overlap score is unchanged and tied sites share the remaining slots equally

#### Scenario: Scientific interpretation
- **WHEN** the Ukrainian notebook runs offline on saved results
- **THEN** it explains which context adds measurable value, reviews all six short G outliers and both eight-mer amplicons, and distinguishes exploratory associations from causal evidence

### Requirement: Retrospective transfer
The workflow SHALL score frozen sequence-only predictions against ALT and HG002 on identical eligible intervals, preserving previous pilot artifacts and excluding external outcomes from model selection. It SHALL leave HG005 untouched.

#### Scenario: Known external outcomes
- **WHEN** the existing HG002 pilot is used
- **THEN** the report identifies the 287-site comparison as retrospective, excludes missing measurements and distinguishes shared-site transfer from independent validation

### Requirement: Reusable panel scoring
The workflow SHALL persist a versioned final model with its feature contract and score unlabeled warm-up intervals using the same transformations as training. Output SHALL include locus identity, support status and predicted fraction in [0,1] where supported.

#### Scenario: Unsupported context
- **WHEN** a proposed interval crosses the amplicon boundary or has a length outside the fitted range
- **THEN** the output preserves the interval with a reason and no numeric estimate

#### Scenario: Repeatable inference
- **WHEN** a fitted model is reloaded and supplied the same valid unlabeled intervals
- **THEN** predictions agree with the original fit within documented numerical tolerance
