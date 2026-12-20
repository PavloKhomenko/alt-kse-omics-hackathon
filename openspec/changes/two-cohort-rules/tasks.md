## 1. Catalogue

- [x] 1.1 `fetch_prostate_catalog.py` with self-check on the APC A×6 example (insertion and deletion matched, unrelated deletion not).
- [x] 1.2 Fetch 6 hg19 prostate studies; commit `prostate_catalog_hits.tsv` and `prostate_catalog_studies.tsv`.

## 2. Two-cohort rules

- [x] 2.1 Step 1 labels and confidence with self-checks; remove the `in_blood` veto.
- [x] 2.2 Step 2 verdicts, binomial test, detection limits with self-checks.
- [x] 2.3 Join catalogue patients (distinct, not summed across studies) and saved gnomAD annotations.
- [x] 2.4 Check determinism; spot-check B340 APC (strand-biased) and the 4 tumor-only alleles (no catalogue indels at those sites).

## 3. Integration

- [x] 3.1 Remove `somatic_candidates.py`, its outputs and the unarchived `somatic-candidates` change.
- [x] 3.2 README: pipeline, rules diagrams, results, layout, setup, progress table.
- [ ] 3.3 Team review, then archive.
