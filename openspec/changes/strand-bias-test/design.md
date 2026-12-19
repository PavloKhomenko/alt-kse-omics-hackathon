## Context

See `proposal.md` for motivation and `specs/homopolymer-strand-bias/spec.md` for the required behaviour. Facts that
shape the approach:

- `results/hp_length_counts.tsv` already has counted reads per sample × homopolymer × strand × observed length, so no
  BAM access is needed.
- Overall every sample is ~50/50 forward/reverse (tumor 49.0–50.8%, blood 48.3–50.5%), but a few whole amplicons are
  read almost only from one strand, consistently across samples (STK11 2–4% forward, FGFR3 ~99%, KIT 91%). Blood is
  far less balanced than tumor (40 vs 4 amplicons outside 30–70% forward); blood and tumor ran on different chips.
- Read-level filters in the counting step are strand-asymmetric (soft-clips and flank failures concentrate on one
  strand at some homopolymers), so the counted strand split can differ from the raw coverage split. The test uses
  counted reads, which is the population the alt fraction is measured in.

## Goals / Non-Goals

**Goals:**
- A per-row, explainable strand-bias flag that later classification can use as one feature.
- Never flag a variant only because its homopolymer is read mostly from one strand.

**Non-Goals:**
- Classifying noise vs germline vs somatic. Strand balance is necessary for a real variant, not sufficient.
- Modelling the noise level itself (cohort baseline), which is a separate step.

## Decisions

**1. Compare per-strand alt fractions (Fisher 2×2), not the variant's forward share against 50%.**
Table `[[alt_fwd, depth_fwd − alt_fwd], [alt_rev, depth_rev − alt_rev]]`. Under no bias the alt fraction is the same
on both strands whatever the coverage split, so one-sided amplicons are handled without a special case.
*Alternative:* binomial test of alt_fwd/alt against 0.5. Rejected: flags every real variant in STK11/FGFR3.
*Alternative:* GATK's SOR / TVC's STB. Same idea, less transparent to explain; Fisher + fold is enough here.

**2. Alt = one exact length; "other" = all other counted reads at that strand.**
Each length change (−2, −1, +1, …) is tested on its own, matching the bedDetail one-row-per-`OBS` output format.

**3. Significance and effect size together.**
With thousands of reads, a 10% vs 7% difference is significant but harmless. A row is `strand_biased` only with BH
q < 0.01 and ≥ 3-fold difference of per-strand alt fractions (0.5 pseudo-count so a zero gives a finite fold).
BH is over all tested rows of both groups.

**4. Explicit `untestable`.**
Fewer than 20 counted reads on either strand, or fewer than 5 alt reads: no p-value, status `untestable`. Downstream
decides how to treat them instead of them silently looking balanced.

**5. Three outputs.**
Row table (`hp_strand_bias.tsv`), cohort summary per homopolymer × alt length × group (`hp_strand_bias_cohort.tsv`),
generated Markdown report (`strand_bias_report.md`). Sorted deterministically.

## Risks / Trade-offs

- [Thresholds 20 / 5 / 0.01 / 3-fold are judgement calls] → constants at the top of the script; the row table keeps
  p, q, fold and counts so any threshold can be re-applied downstream.
- [Symmetric noise passes] → expected; it is the cohort baseline step's job (see Measured: ATM T×8).
- [Blood and tumor on different chips] → biased rates are reported per group; nothing pooled across groups.

## Measured

- Runtime ~45 s for 60,968 rows (Fisher loop in Python); no BAM access.
- Status: tumor 18,115 balanced / 7,991 biased / 9,064 untestable (30.6% of testable biased);
  blood 12,231 / 4,669 / 8,898 (27.6%).
- Bias grows with run length up to 7 (28% at 4, 58% at 7) and drops at 8+ (32%): on the longest runs both strands are
  noisy, so the noise is symmetric and the strand test can no longer see it.
- Direction depends on the base (tumor, biased rows): A and C runs are biased mostly on the forward strand, G and T
  runs mostly on the reverse strand (e.g. T −1: 327 forward vs 1,036 reverse).
- Three G×4 sites look like ~20–40% "heterozygous" deletions in every sample if strands are pooled, but are one-sided
  in all 67 samples: PDGFRA chr4:55144123 (fwd 0.7% vs rev 87%), KDR chr4:55962565 (fwd 41% vs rev 0.2%), TP53
  chr17:7579409 (fwd 0% vs rev 47%). Without this test they would be called germline in every patient.
- Limitation: ATM T×8 chr11:108204733 −1 is `balanced` at ~46% VAF in every tumor (and ~25% in blood). Present in all
  samples, so almost certainly symmetric long-run noise; the strand test alone cannot catch it.
- One-sided amplicons behave as designed: STK11 chr19:1220311 G×4 (1.4% forward coverage), 10 testable rows, 0 biased.
