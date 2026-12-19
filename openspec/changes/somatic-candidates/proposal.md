## Why

The main problem asks to tell sequencing noise, germline variants and true somatic mutations apart. The cohort step
gives each site a tumor background and the strand test flags one-sided alleles; neither looks for the profile of a
real tumor mutation. Sample context (from the organisers): tumors are prostate cancer from men; blood is whole blood
from unrelated women without blood cancer, so it carries no prostate tumor DNA and is not a matched normal. A real
somatic homopolymer indel should be high in one or a few tumors, near background in the other tumors and in every
blood sample, on both strands, and reproduced in a technical replicate when there is one.

## What Changes

- Add a step that finds tumor alleles far above the same site × length in the other tumors (robust z over all eligible
  tumors, zeros included, plus an absolute margin and a minimum read count).
- For each outlier, list every reason against a real mutation: excluded site, strand-biased, also present in blood,
  recurrent in more than 3 patients, not reproduced in the replicate (hard); strand untestable, sample that is an
  outlier everywhere, sample QC flag, site flag (soft). Verdict: `candidate`, `low_confidence`, `recurrent` or `noise`.
- Profile every tumor's outlier count, so a technically noisy sample (or an MSI-like tumor) is visible as such.
- Write the outlier table, the per-sample noise table and a generated Markdown report.

## Capabilities

### New Capabilities
- `somatic-candidates`: tumor-outlier search at homopolymers with explicit evidence per outlier and per-sample noise.

### Modified Capabilities
<!-- none -->

## Impact

- New script `scripts/somatic_candidates.py`; outputs `results/hp_somatic_candidates.tsv`, `results/hp_sample_noise.tsv`,
  `results/somatic_candidates_report.md`.
- Consumes `hp_length_counts.tsv`, `hp_read_filter.tsv`, `hp_site_qc.tsv`, `hp_strand_bias.tsv`, `alignment_qc.tsv`;
  reuses `depth_table` / `allele_grid` from `scripts/cohort_stats.py`. No new dependencies, no BAM access.
- Out of scope: population frequencies (gnomAD) for germline calls; in-silico spike-ins to measure sensitivity.
