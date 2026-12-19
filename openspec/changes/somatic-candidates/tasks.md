## 1. Search

- [x] 1.1 Create `scripts/somatic_candidates.py` with constants at the top; fail fast naming the producing script for each missing input
- [x] 1.2 Robust z per group × site × length over eligible samples (reuse `depth_table` / `allele_grid` from `cohort_stats.py`)
- [x] 1.3 Tumor outliers (z ≥ 5, excess ≥ 5%, ≥ 10 alt reads); per outlier: patients, blood presence, replicate presence, strand status, site status/flags, sample QC
- [x] 1.4 Verdict from hard/soft reasons; self-check of the verdict rules and robust z on synthetic input before reading tables

## 2. Outputs

- [x] 2.1 `results/hp_somatic_candidates.tsv`, `results/hp_sample_noise.tsv`, `results/somatic_candidates_report.md`, sorted deterministically

## 3. Verification and docs

- [x] 3.1 Run on the cohort; record verdict counts, noisy sample and replicate checks in `design.md`
- [x] 3.2 Re-run and confirm byte-identical outputs
- [x] 3.3 Update `README.md`
- [ ] 3.4 Team review, then archive and copy the spec to `openspec/specs/somatic-candidates/`
- [ ] 3.5 Follow-up change: in-silico spike-ins to measure sensitivity; gnomAD lookup for recurrent / high-fraction alleles
