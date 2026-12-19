## Why

Strand bias is the strongest single sign of Ion Torrent homopolymer noise in this data (EDA: KDR A×7 −1 deletion in
65% of forward reads vs 4.8% of reverse). The naive rule "variant must be 50/50 between strands" is wrong for this
panel: a check of all 67 BAMs showed that the reads themselves are not 50/50 at some homopolymers. Whole amplicons
are read almost only from one strand (STK11 2–4% forward, FGFR3 ~99% forward, KIT 91%), consistently from sample to
sample. A real variant there is just as one-sided as its coverage, and a 50/50 rule would discard it. The test must
compare the variant's strand split with the coverage split at the same homopolymer in the same sample.

## What Changes

- Add a step that, for every sample × homopolymer × observed non-reference length in `results/hp_length_counts.tsv`,
  compares the fraction of reads with that length on the forward and on the reverse strand (Fisher's exact test on
  alt vs all other reads × strand), with Benjamini–Hochberg correction over all tested rows.
- Give each row a status: `untestable` (too few reads on one strand or too few alt reads), `balanced`, or
  `strand_biased` (significant and per-strand alt fractions differ at least 3-fold), plus the dominant strand.
- Summarise per homopolymer × length change across the cohort (in how many samples it is biased, which strand), and
  write a short generated Markdown report with the key numbers.

## Capabilities

### New Capabilities
- `homopolymer-strand-bias`: per-sample strand-bias test for every homopolymer length variant, coverage-aware, with
  cohort summary and report.

### Modified Capabilities
<!-- none: reads hp_length_counts.tsv as is -->

## Impact

- New script `scripts/strand_bias_test.py`; outputs `results/hp_strand_bias.tsv`, `results/hp_strand_bias_cohort.tsv`,
  `results/strand_bias_report.md`.
- Consumes `results/hp_length_counts.tsv`, `results/warmup_homopolymers.tsv`, `results/alignment_qc.tsv`. No BAM access.
- New dependency: `scipy` (Fisher's exact test, BH correction), added to `environment.yml`.
- Out of scope: the noise/germline/somatic classification itself. Strand bias becomes one of its inputs.
