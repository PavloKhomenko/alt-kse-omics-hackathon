## Context

See `proposal.md`. Inputs are the per-sample length counts and filter tables, the cohort site QC (usable/excluded,
flags), and the strand test. The tumor and blood groups ran on different chips and differ in noise level ~2×, so every
background is per group. Two tumors were sequenced twice (B351_26/27, B355/B355_2).

## Goals / Non-Goals

**Goals:** a short, explainable list of tumor-specific homopolymer alleles, each with the evidence for and against it;
make sample-level noise visible instead of letting one bad library fill the list.

**Non-Goals:** a probabilistic noise model; germline calls from population frequencies; sensitivity estimation.

## Decisions

**1. Outlier = robust z over the tumor cohort plus an absolute margin.**
Per site × length: median and 1.4826 × MAD of the allele fraction over all tumors with ≥ 100 counted reads, absent
alleles counted as 0. Outlier: z ≥ 5, ≥ 5 percentage points above the median, ≥ 10 alt reads. MAD has a 0.5% floor,
so a site whose background is all zeros does not call 2 stray reads. 5% matches the usual Ion AmpliSeq detection limit.
With 38 tumors, a variant in ≤ 3 of them barely moves median or MAD. *Alternative:* binomial test against the median.
Rejected: at 1–3 k reads it calls tiny sample-to-sample wobble significant (overdispersion).

**2. "Present" in blood or replicate uses a lax cut (z ≥ 3, ≥ 2 points above that group's median).**
The question there is "is it there at all", so the cut errs toward calling noise. Blood is compared with blood's own
background (batch effect).

**3. Hard vs soft reasons.**
Hard (→ `noise`): excluded site, strand-biased, present in any blood sample, not reproduced in the replicate.
`recurrent` (> 3 patients) has its own verdict: germline or site noise, to be checked against population data.
Soft (→ `low_confidence`): strand untestable, noisy sample, sample QC flag, site flag.

**4. Noisy sample = ≥ 5× the cohort median of lax outliers and ≥ 20.**
Reported per tumor with deletion/insertion split and strand-biased share, so a reader can tell a technical pattern
(many short runs, ins ≈ del, mostly one strand) from an MSI-like one (deletions in longer A/T runs, both strands).

## Risks / Trade-offs

- [Lax blood cut over 29 samples can hit by chance at noisy sites] → conservative on purpose; `n_blood_present` is
  kept, so a reader can re-apply a stricter rule.
- [Sensitivity unknown without ground truth] → next change: in-silico spike-ins of known deletions at 5–30%.
- [A true somatic variant in a noisy sample is down-weighted] → it stays visible as `low_confidence`, not dropped.

## Measured

- Runtime ~2 s; outputs byte-identical on re-run.
- 38 tumor outliers: 35 `noise`, 3 `low_confidence`, 0 `candidate`, 0 `recurrent`.
- B340 (`IonXpress_018`) is the only noisy sample: 59 lax outliers vs cohort median 2; 70% strand-biased, 31 deletions
  vs 28 insertions, mostly 4–5-mers. Overall homopolymer error is normal (2.15% vs 1.94% median), and it has the fewest
  reads of all tumors (304 k). Technical, not MSI-like. 28 of the 38 outliers come from it.
- Replicates: the B355 STK11 C×4 −1 (13.4%) is at background in B355_2 (4.4%); the B351_26 PTEN T×4 +1 is absent in
  B351_27. Both noise.
- The 3 `low_confidence` rows are all from B340: VHL T×5 −1 at 14% (balanced, not in blood) and two FGFR3 G×4/G×5 +1 at
  6–12% on a single-strand amplicon (untestable). VHL is a kidney-cancer gene, rarely mutated in prostate cancer.
- No tumor allele shows a germline-like pattern (~50% / ~100% in some tumors only). Conclusion for this cohort: no
  confident somatic homopolymer mutation at ≥ 5% allele fraction, consistent with the low mutation burden of prostate
  cancer and a panel whose homopolymers are mostly 4–5-mers.
