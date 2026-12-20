## Why

Our noise / germline / somatic rules are our own. The jury will ask whether published methods agree, and whether B340's many outliers are microsatellite instability (a real cancer feature) or a technical problem.

## What Changes

- `scripts/msi_score.py`: MSI-like score per sample (MSIsensor-pro idea) within each cohort, with blood as the negative control, the deletion and strand pattern of unstable sites, and a check whether noise follows the IonXpress barcode across the two runs.
- Needlestack v2.0.0 (robust negative binomial regression across the cohort, indels supported) run per cohort on the 448 homopolymers, compared with the two-cohort rules.
- `scripts/catalog_cooccurrence.py`: in public prostate cancers, do homopolymer mutations cluster in the same tumors (shuffle test), and is broken DNA repair (MSI score, mutation burden, truncated MMR gene) the reason? Gives the reference picture of real broken repair that B340 is compared with.
- `scripts/zero_shot_lm.py`: zero-shot DNA language model (HyenaDNA, no training) scores vs measured instability.
- README: related methods with citations, and which tools do not apply.

## Impact

New result files only. No existing output changes.

## Measured (2026-12-20)

- MSI-like score: B340 13.3% unstable sites (tumor median 0.5%), VP_3434 10.2% (blood median 1.3%), both labelled technical because the same barcode is flagged in both runs (deletions 58%, both strands 51–57%: weak evidence alone, since broken repair gives mostly but not only deletions, Kim 2013, COSMIC ID1/ID2). B356 and B345 (2.4%, 2.2%) are `unclear`. Same barcode IonXpress_018; tumor vs blood score per barcode Spearman 0.42 (p = 0.027, 27 barcodes).
- Needlestack `-B -Q 0`: 58 homopolymer calls (tumor 32, blood 26); fractions match ours (r = 0.983); PTEN VP_4251 +1 at 50%, QVAL 1000; B340 ALK, PIK3CA ×2, MET confirmed; 45/58 strand-biased by our test (Needlestack flags 1); 27/58 on barcode 018. Defaults: PTEN +1 not called.
- Public prostate co-occurrence: 3,591 people; 92 with a homopolymer hit, 6 with two or more vs ~1 by chance (p = 0.0007). All 6 hypermutated, 2 with truncated MSH2; none left without the 108 repair-sign people. Repair sign → hit odds ratio 10.8.
