## Context

Stage one (df6ecfb) found C-oriented excess among 76/92 and 27/38 selected C/G loci. The 47 original extraction windows can group dependent loci.

## Goals / Non-Goals

Assess sensitivity and specificity before any ML changes. No mechanistic or clinical claims.

## Decisions

- Use all 964 loci. Repeat the verified genotype and depth protocol. Reconcile every run and every C/G deletion count. Count length 5 separately for insertions. Use C minus G and T minus A in the expected read orientation (pyrimidine minus purine). Compute median signed differences over four eligible runs before thresholding at absolute 10 pp. Report all loci including ties as well as the selected subsets.
- For C/G deletions, repeat using ≥50 counts on each strand and separately with minor strand share ≥1/3 in every run. Stratify by the sign of the median over runs of the within-run difference in median 5′ offsets (C earlier by ≥10 bases, C later by ≥10, otherwise near). This is descriptive and does not match individual reads.
- Drop each run in turn from the same complete loci. Omit each original window separately. Bootstrap complete windows with replacement 2000 times at seed 20261220, reporting percentile intervals separately per donor. Never pool technical runs or related donors.
- Advance to a grouped ML comparison only if C still predominates (>50% among selected) for each donor in both depth checks and all window and run omissions. Missing selected subsets are inconclusive. Report position strata and controls separately. If A/T shows comparable asymmetry, include a general pyrimidine control in any future model. Avoid inference of uniqueness from small control counts.

## Risks / Trade-offs

Selection on magnitude inflates extremes. Window resampling only describes local sensitivity. Direction, genomic context and read position can remain confounded.
