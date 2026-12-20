## 1. Test core

- [x] 1.1 Create `scripts/strand_bias_test.py`: constants at the top (MIN_STRAND_DEPTH 20, MIN_ALT_READS 5, FDR_Q 0.01, MIN_FOLD 3, PSEUDO 0.5); fail fast with a message naming the producing script if `hp_length_counts.tsv`, `warmup_homopolymers.tsv` or `alignment_qc.tsv` is missing
- [x] 1.2 Build the strand table: per sample × homopolymer × non-reference length, per-strand depth (all counted reads) and per-strand alt reads, zero-filled
- [x] 1.3 Fisher 2×2 per testable row, BH over all tested rows, fold with pseudo-count, dominant strand, status
- [x] 1.4 Self-check on synthetic counts (one-sided coverage het, even het, forward-only and reverse-only noise, low strand depth, few alt reads, significant but < 3-fold); run before reading any table

## 2. Outputs

- [x] 2.1 Write `results/hp_strand_bias.tsv` with warm-up annotation and QC flags, sorted deterministically
- [x] 2.2 Write `results/hp_strand_bias_cohort.tsv` (homopolymer × alt length × group)
- [x] 2.3 Write the generated `results/strand_bias_report.md`

## 3. Verification and docs

- [x] 3.1 Run on the full cohort; record runtime and status counts in `design.md`
- [x] 3.2 Spot-check suspicious sites against `hp_read_filter.tsv` (PDGFRA/KDR/TP53 G×4, ATM T×8) and record in `design.md`
- [x] 3.3 Re-run and confirm byte-identical outputs
- [x] 3.4 Add `scipy` to `environment.yml`; update `README.md` with the command and outputs
- [x] 3.5 Team review, then archive the change and copy the spec to `openspec/specs/homopolymer-strand-bias/`
