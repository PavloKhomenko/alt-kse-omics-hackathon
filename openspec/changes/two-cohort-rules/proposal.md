## Why

Tumor and blood differ in people (men with prostate cancer vs unrelated women without blood cancer), tissue and sequencing run, and blood has ~2× the homopolymer error (not a depth effect: `depth_bootstrap.py`). The old tumor screen (`somatic_candidates.py`, never archived) vetoed tumor alleles that were also raised in blood, mixing the cohorts. And because every tumor is prostate cancer, an allele seen in most tumors could be a recurrent cancer mutation rather than machine error; nothing tested that.

## What Changes

- **Replaces** the unarchived `somatic-candidates` change and `scripts/somatic_candidates.py` (+ `hp_somatic_candidates.tsv`, `somatic_candidates_report.md`).
- New `scripts/fetch_prostate_catalog.py`: indels at panel homopolymers from 6 public hg19 prostate cancer studies on cBioPortal (~4,900 tumors, Illumina). Only gene names are sent. Output committed, so the rest stays offline.
- New `scripts/two_cohort_rules.py`:
  - Step 1, inside each cohort: outliers against the same cohort only, technical vetoes, then germline-like vs low-fraction by allele fraction on both strands, with confidence.
  - Step 2, between cohorts per allele: `machine_shared` / `machine_tumor_run` / `machine_blood_run` / `possible_cancer` / `background`, using blood presence and a binomial test against the highest public prostate cancer rate.
  - Per-site detection limit, so known prostate frameshifts hidden in machine noise are visible.

## Capabilities

### New Capabilities

- `two-cohort-rules`

## Impact

`hp_sample_noise.tsv` now covers both cohorts (new `group` column). Teammates' classifier, notebooks and the BED outputs are untouched.
