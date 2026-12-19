## Decisions

1. **Never pool the cohorts.** Robust z, noisy-sample profile and outlier counts are computed per cohort. Blood is not a matched normal (no pairs) and not a shared error baseline (different run).
2. **Blood is used only per allele, in step 2.** An allele systematic in tumors and also carried by blood (median ≥ 0.5%) is seen in people without prostate cancer on another run, so it is not cancer.
3. **Public prostate cancers as the cancer reference.** A reference genome is one healthy sequence and cannot say what prostate cancer looks like. Mutation calls from large Illumina prostate studies can. Studies overlap, so we use the highest single-study rate, at least 1/2069 (largest study), as the upper bound for a real mutation's frequency.
4. **Test.** k tumors carrying the allele at ≥ 1% out of n measured; P(X ≥ k) under Binomial(n, rate). p < 1e-6 → machine. A real cancer mutation is in a minority of tumors at varying fractions; machine error is in nearly all at a uniform fraction.
5. **Germline vs clonal in tumors is not resolvable** without a matched normal: label `germline_or_clonal`.
6. **Detection limit** per site = cohort median + max(5 points, 5 × robust SD).

## Measured (2026-12-20)

- Step 1: tumor 30 noise, 8 `somatic_candidate` (all B340, low confidence: noisy sample); blood 23 noise, 1 `germline_like` (VP_4251 PTEN A×6 +1, 52%), 6 `blood_low_vaf`. Noisy samples: B340 (59 vs median 2), VP_3434 (48 vs 6).
- Step 2: 494 `machine_shared`, 4 `machine_tumor_run` (RB1 T×5 ±1, APC A×4 −1, KRAS T×4 −1; 19–28 carriers, 0 catalogue patients, p < 1e-50), 67 `machine_blood_run`, 0 `possible_cancer`, 881 background.
- Catalogue: 129 pure homopolymer length changes at panel sites; most frequent APC A×6 +1 (T1556Nfs*3), 34 patients (< 1%). Our tumor detection limit there: 9.8%.
- B340 APC A×6 +1 at 10.6% is strand-biased (30% vs 4%) → noise.
- VP_4251 PTEN A×6 +1 = N323Kfs*2, 8 catalogue patients: a known cancer frameshift at 52% in blood; needs independent confirmation.
- Runs in ~3 s, byte-identical on re-run.
