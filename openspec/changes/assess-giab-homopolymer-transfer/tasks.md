## 1. Freeze the evaluation before opening external outcomes

- [x] 1.1 Build a unique interval inventory and deterministic five-fold assignment for 421 usable loci across 190 amplicons. Assert no group overlap or repeated allele weighting.
- [x] 1.2 Publish the training-only length baseline and prediction schema. Verify fallback for missing lengths, split provenance and duplicate rejection. Freeze any teammate predictions before scoring.

## 2. P0 — Establish HG002 feasibility

- [x] 2.1 Pin SRR1767406, its BAI, GRCh37 reference identity and matching HG002 v4.2.1 BED/VCF resources in an isolated manifest. Verify source versions and cached checksums.
- [x] 2.2 Reproduce 440/448 and 414/421 confidence-region counts. Test contig aliases, boundary indels, ambiguous genotype and unavailable benchmark evidence.
- [x] 2.3 Implement bounded indexed access with resume and resource accounting. Simulate ignored ranges, changed files, timeout and exhausted byte budget.
- [x] 2.4 Run the ten-amplicon probe. Record measured cost and coverage, estimate remaining work and continue only within budget. Preserve incomplete status on interruption.
- [x] 2.5 Reconcile retained and rejected counts with existing ALT conventions. Test strand and total depth boundaries, covered zero and missing observations.

## 3. P0 — Interpret external observations

- [x] 3.1 Produce one row per ALT interval with reasons and separate tumor and blood comparisons. Check each denominator and suppress incomplete panel summaries.
- [x] 3.2 Write Ukrainian case reviews for all six G×4 outliers and both eight-mer amplicons, including exclusions, assay differences and single-donor limits.

## 4. P1 — Verify grouped scores and reproducibility

- [x] 4.1 Score frozen baseline and eligible optional predictions separately on ALT and HG002. Verify common support, MAE units, tied or constant ranks and paired amplicon bootstrap intervals.
- [x] 4.2 Run deterministic null and length-only synthetic controls. Confirm no synthetic rows enter training, cohort counts or reported experimental metrics.
- [x] 4.3 Document online pilot and offline report commands, regenerate without network, verify current ALT result checksums and report unavailable evidence explicitly.
