## MODIFIED Requirements

### Requirement: Explanatory notebook
`notebooks/02_cohort.ipynb` SHALL run top to bottom from the result tables alone, without BAMs. It SHALL include a figure or table and a short Ukrainian interpretation for each of the following topics — site exclusion funnel, tumor versus blood differences and possible batch effects, homopolymers near and across amplicon edges, strand coverage and strand-specific error, the long-run problem, instability ranking, replicate concordance where verified, B343 and outlier alleles. It SHALL distinguish descriptive similarity from verified replication and leave biological origin unresolved without supporting evidence.

#### Scenario: Clean execution
- **WHEN** the notebook is executed with `jupyter nbconvert --execute`
- **THEN** it finishes without errors and its figures are stored in the notebook

#### Scenario: Unverified repeat samples
- **WHEN** the B351 or B355 comparisons lack verified replicate evidence
- **THEN** the report describes similarity only and draws no estimate of technical reproducibility from these comparisons

## ADDED Requirements

### Requirement: Measurement coverage accounting
The report SHALL reconcile all warm-up intervals against the QC inventory and distinct ranked intervals, list missing intervals with exclusion reasons and eligible sample counts per group, and explain the effect of read rejection on measured fractions.

#### Scenario: No eligible measurements
- **WHEN** the current NPM1 13-base run has no samples reaching 100 counted reads
- **THEN** the report identifies it as unmeasurable, shows its read rejection breakdown and leaves instability unavailable
