## Context

ALT evidence is in results/strand_by_length/report.md and orientation.tsv (93fcf06). Only the blood cohort had strong cases in both reference strata. The archived GIAB tables results/motifs/runs.tsv and results/hg003/runs.tsv combine all alternative lengths. Reuse the frozen 964-locus interval list, assembly, run identities, donor-specific genotype checks, read filters and verified cached ranges. Keep HG005 closed.

## Goals / Non-Goals

Test whether the same read orientation tends to lose one base on external loci. No model tuning, new cohorts, causal inference about polymerase chemistry or patient classification.

## Decisions

1. Use the reference CCCC and GGGG subset without selecting by prior instability or model score. Verify source checksums, donor genotype across the locus and ±3 bp, and original QC. Require ≥100 counted reads including ≥25 per strand per run. For each donor require all four runs in the primary estimate. List exclusions and denominators. Report any missing cache before attempting additional acquisition.
2. For each run compute 100 × (reverse length-three fraction minus forward length-three fraction). Multiply by +1 for reference G and −1 for reference C. Positive means greater loss in expected CCCC reads. Preserve both raw and normalized differences. Use the median of the four signed differences at each locus before applying absolute thresholds.
3. Primary cutoff is ≥10 percentage points in magnitude. Report positive / selected, both directional counts and eligible totals separately for each donor and reference stratum. Repeat at 5, 15, 20 and with all eligible loci including ties. Report per-run signs and strata by chromosome to expose clustering. Include the unnormalized strand direction as a control.
4. Select on HG002 alone for the matched check and report how many have the same sign and reach ≥10 in HG003, fall below threshold, reverse sign or lack coverage. Also show all shared loci. Never pool the donors. Mark consistency descriptive only if the C direction predominates in each donor and both reference strata at 10. Report missing strata as inconclusive and mixed signs as mixed evidence. Show exact sample sizes even for tiny strata.

## Risks / Trade-offs

The donors are related and share sequencing technology. Four technical runs per donor differ from ALT cohorts of 29 and 38 individuals. The locus set was previously analyzed for other outcomes. Orientation combines template, incorporated base and local context. Conditional selection can amplify extreme estimates. A follow-up feature comparison needs a separate grouped evaluation.
