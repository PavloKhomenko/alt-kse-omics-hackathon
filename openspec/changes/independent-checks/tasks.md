## 1. MSI-like score

- [x] 1.1 Leave-one-out baseline per cohort and site, both-strand check, sample flag at 3 robust SD; self-check.
- [x] 1.2 Barcode effect: Spearman of tumor vs blood score over barcodes used in both runs.
- [x] 1.3 Label flagged samples by the barcode partner and the blood control first; deletion pattern second (literature: mostly, not only, deletions).
- [x] 1.4 Public prostate co-occurrence and repair signs (`catalog_cooccurrence.py`).

## 2. Needlestack

- [x] 2.1 Build v2.0.0 natively (arm64) from the tagged source with its tests; run per cohort on homopolymers ±2 bp with `-B -Q 0` (defaults miss the 52% PTEN insertion).
- [x] 2.2 Compare calls with `hp_cohort_outliers.tsv` (`needlestack_compare.py`).

## 3. Zero-shot language model

- [ ] 3.1 Score usable sites with HyenaDNA (tiny 1k, small 32k); Spearman with instability and with the residual after length × base.

## 4. Integration

- [x] 4.1 README related methods and MSI / barcode result.
- [ ] 4.2 Team review, then archive.
