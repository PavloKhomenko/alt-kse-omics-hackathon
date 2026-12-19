## 1. Cohort statistics script

- [x] 1.1 Create `scripts/cohort_stats.py`: constants (MIN_READS 100, MIN_STRAND_FRAC 0.10, STRAND_GAP 0.30, TOO_LONG 10, NEAR_EDGE 5, EXCESS 0.10), input checks that name the producing script
- [x] 1.2 Site QC: per-site status, reasons and flags from warm-up annotation and pooled per-group/per-strand counts; write `results/hp_site_qc.tsv`
- [x] 1.3 Per-sample allele fractions (pooled and per strand, zero-filled for samples with enough depth), group background and excess; write `results/hp_sample_alleles.tsv` with alignment-QC flags joined
- [x] 1.4 Cohort stats per site × group × length (n samples, median, IQR, per-strand medians, n above background, instability, status); write `results/hp_cohort_stats.tsv`
- [x] 1.5 bedDetail writer: `REF/OBS/ANCHOR`, name, amplicon, extra stat columns, ranking by tumor instability with excluded sites last; write `results/homopolymer_hotspots.bed`
- [x] 1.6 Self-check (QC rules on synthetic site summaries, `REF/OBS/ANCHOR` cases) run before reading inputs; deterministic sorting

## 2. Verification

- [x] 2.1 Run it, re-run and confirm byte-identical outputs; check that the 22 crossing runs and the two long runs are excluded, and that PDGFRA/TP53 G×4 are usable with `strand_artifact`
- [x] 2.2 Spot-check: PTEN chr10:89720811 length 7 in VP_4251 (~0.5 both strands, background ~0.03); one bed line against the example's format; median fractions of one site recomputed by hand from `hp_length_counts.tsv`

## 3. Notebook

- [x] 3.1 Generate `notebooks/02_cohort.ipynb`: exclusion funnel, batch effect (error by length, tumor vs blood), amplicon edges (zone vs not-spanning/clipped/error, crossing examples)
- [x] 3.2 Add strand sections: strand coverage share, err_f vs err_r scatter with flagged sites, length distributions for PDGFRA/TP53 G×4 and KDR A×7 by strand; long-run section (ERBB4/NPM1 length distributions vs a 6-mer)
- [x] 3.3 Add instability ranking (top regions table, samples × top sites heatmap) and odd cases (replicate concordance with the STK11 outlier, B343, outlier alleles table with PTEN/NOTCH1), plus a conclusions table
- [x] 3.4 Execute the notebook in place without errors and check that the numbers in the text match the outputs

## 4. Docs

- [x] 4.1 Update `README.md` with the command, outputs and notebook
