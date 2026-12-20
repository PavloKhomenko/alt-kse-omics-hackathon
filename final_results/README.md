# Final results: start here

This folder holds the results that answer the task. It is rebuilt from `results/` by:

```
python scripts/build_final_results.py
```

Everything here is either a copy of a file in `results/` or a table joined from those files. Nothing is edited by hand.

Coordinates are hg19. In `.tsv` and `.bed` files, `start` is 0-based. The `position` column is 1-based, like a genome browser.

## The answer in four lines

1. The panel has **448 homopolymers** of length ≥ 4. **421** are good enough to measure.
2. Misreads grow with length: about 1.4% of reads at length 4 and about 30% at length 8. Most misreads are a missing base. The blood run is noisier than the tumor run at 91% of sites.
3. Out of ~60,000 sample × allele tests, **one variant is clearly real**: a PTEN A×6 → A×7 insertion in blood sample VP_4251.
   - About 52% of its reads carry it, on both strands, so it sits on one of the person's two DNA copies (inherited).
   - ClinVar lists it as Pathogenic (Cowden syndrome).
   - All four methods call it.
4. Three more alleles in tumor B340 (ALK, MET, PIK3CA) pass most methods. B340 is the noisiest sample in both runs (barcode 018), so they stay **unconfirmed**. Everything else is machine noise.

## Folder guide

| Folder | Task part | Open first |
|---|---|---|
| `1_warmup/` | Warm-up: homopolymers > 3 bases, ranked by length | `warmup_homopolymers.tsv` |
| `2_cohort_stability/` | Main problem, part 1: how stable each homopolymer is, per sample and across the cohort | `homopolymer_hotspots_strict.bed` (submission format), `least_stable_sites.tsv` |
| `3_classification/` | Main problem, part 2: noise vs germline vs somatic, every method side by side | `calls_by_method.tsv`, `samples_by_method.tsv` |
| `4_other_checks/` | Experiments that test the methods and explain the errors | the `.png` figures and the `*_report.md` files |

The ML bonus lives in [notebooks/04_ml_noise_prediction.ipynb](../notebooks/04_ml_noise_prediction.ipynb) and `results/ml/`. See the "Other analyses" section below.

---

## 1_warmup

`warmup_homopolymers.tsv` has one row per homopolymer, longest first. Columns:
- coordinates, base, length, gene, amplicon
- distance to the amplicon edge
- 10 bases of flank on each side

| Length | 4 | 5 | 6 | 7 | 8 | 13 | 14 |
|---|---|---|---|---|---|---|---|
| Sites | 311 | 96 | 25 | 9 | 5 | 1 | 1 |

## 2_cohort_stability

Reads were aligned with minimap2. A homopolymer's length in a read is counted between the fixed bases on each side (anchor to anchor), so it doesn't depend on where the aligner placed the gap.

Tumors (38, run 368OW) and blood (29, run P897M) are always summarised separately.

| File | One row is | Use it for |
|---|---|---|
| **`homopolymer_hotspots_strict.bed`** | one homopolymer × one observed length, e.g. `REF=TTTTTTTT;OBS=TTTTTTT` | **the submission file**, in the organisers' 6-column bedDetail format. Ranked by tumor instability; excluded sites last. |
| `homopolymer_hotspots.bed` | same as above + the reference-length line | the same ranking with 11 statistics columns (median and IQR allele fraction, carriers, instability per group) |
| `least_stable_sites.tsv` | one homopolymer | **where the panel is least stable**: instability in each group and the most common wrong length |
| `hp_cohort_stats.tsv` | homopolymer × group × observed length | cohort median and quartiles of the allele fraction, overall and per strand |
| `hp_sample_alleles.tsv` | sample × homopolymer × observed length | **per-sample consistency**: depth, alt reads, fraction per strand, distance from the group background |
| `hp_length_counts.tsv` | sample × homopolymer × strand × length | raw read counts behind everything |
| `hp_site_qc.tsv` | homopolymer | usable or excluded, and why |
| `hp_read_filter.tsv` | sample × homopolymer × strand | reads counted and reads removed, with reasons |
| `alignment_qc.tsv`, `amplicon_depth.tsv` | sample / sample × amplicon | reads, mapping rate, on-target rate, depth |

**Instability** is the median over samples of the share of reads that do not have the reference length.

**Least stable sites (tumor):**
- ATM T×8: 51%
- PDGFRA G×4: 42%
- ATM T×8: 38%
- TP53 G×4: 26%
- ATM T×6: 25%
- STK11 G×4: 25%

Several short G×4 runs are much worse than their length predicts, and most of their errors come from one strand. This is a sequencing artifact.

**Excluded sites (27):**
- 22 near a primer
- 10 with low depth
- 2 too long to measure

Some sites have more than one reason.

## 3_classification: how to read `calls_by_method.tsv`

One row is **one sample × one allele** that at least one method did not throw out. That gives 109 rows. Rows are sorted from strongest to weakest.

### The methods (columns)

| Column | Method | Says "real" when |
|---|---|---|
| `rules_step1` | **Two-group rules, step 1** (ours). The sample is compared with the other samples of *its own group*: median and MAD, leaving itself out. | robust z ≥ 5, ≥ 5 points above the median, ≥ 10 reads, and it passes the strand test. Labels: `germline_like` (blood, ~50% of reads), `germline_or_clonal`, `somatic_candidate` (tumor, lower fraction), `blood_low_vaf`. `noise` = vetoed. `not_an_outlier` = did not stand out. |
| `rules_step2_allele` | **Two-group rules, step 2.** Is the *allele* common across a whole group? | This describes the machine background of the allele, not this sample. `machine_shared` means most samples in both runs carry a little of it. A sample can still stand far above that background, as PTEN does. |
| `classifier` | **Pavlo's classifier.** Per-strand control distributions, strand balance, sample noise, catalogue and gnomAD. | `likely_germline` or `somatic_candidate`. Otherwise `uncertain` / `noise`. |
| `shearwater_both_strands` | **Dzvinka's Shearwater.** A beta-binomial noise model fitted on the other samples, with a Bayes factor per strand. | Posterior ≥ 0.9 with evidence on **both** strands. |
| `shearwater_one_strand` | Same model, one strand is enough. | Shown for comparison. The extra calls are one-strand evidence, the machine's signature. |
| `needlestack` | **Needlestack**, a published caller that also uses the cohort as its noise model. | `called` with filter PASS. It does not test strand balance itself. |
| `clustering_isolation_pct` | **Dzvinka's clustering** (UMAP + k-means + isolation forest). | Percentile of distance to the nearest neighbours. 1.0 = the most isolated row of ~60,000. Only the four most isolated rows were saved by the notebook. |
| `strand_test` | Fisher test of forward vs reverse fraction (BH q < 0.01, ≥ 3×). | `balanced`. `strand_biased` = machine error. `untestable` = too few reads on one strand. |
| `clinvar_*`, `catalog_patients`, `population_*` | ClinVar, public prostate cancer cases (cBioPortal), gnomAD | Context only. A ClinVar match does not make a call real: noisy-sample artifacts match ClinVar too. |

### The summary columns
`n_methods_agree` counts how many of four methods call the row: rules step 1, classifier, Shearwater both strands, Needlestack.

`verdict` is set as follows:

| verdict | rule | rows |
|---|---|---|
| `real: inherited (germline-like)` | all 4 agree, sample not noisy, 35–65% of reads | 1: PTEN A×6 → A×7, VP_4251 |
| `unconfirmed: noisy sample` | ≥ 3 agree, but the sample is the noisy B340 | 3: ALK C×6 → C×5, MET T×4 → T×5, PIK3CA C×5 → C×4 |
| `likely noise` | fewer than 3 agree | 22 |
| `noise: one strand only` | the strand test fails | 83 |

### `samples_by_method.tsv`
One row per sample:
- reads, depth
- how many weak outliers it has compared with its group (`n_lax_outliers`, `noisy`)
- the MSI screens
- how many calls each method makes in it

B340 stands out on every count. Its extra deletions are on one strand only (`pooled_deletion_z_fwd` 4.5 vs `_rev` −0.4), which points to a technical cause rather than broken DNA repair.

### Full method outputs (too big to copy, in `results/`)
- `hp_variant_classification.tsv`: the classifier, every sample × allele
- `hp_shearwater.tsv`: Shearwater, every test. Written by `notebooks_dzvinka/shearwater_calling.ipynb`.
- `hp_strand_bias.tsv`: the strand test, every sample × allele

Copied here: `hp_cohort_outliers.tsv` (step 1), `hp_cohort_comparison.tsv` (step 2), `needlestack_comparison.tsv`, `clinvar_hits.tsv`.

## 4_other_checks

| File | Question | Answer |
|---|---|---|
| `error_pattern.png` / `_report.md` | What do machine errors look like? | Mostly a missing base: 63% (tumor run), 60% (blood run), 71–81% in A/T runs of 6–8. More errors in longer runs. |
| `depth_bootstrap_report.md` | Is blood noisier only because it is shallower? | No. Tumors thinned to blood depth keep half the error (1.98% vs 3.83%), so the run causes it. |
| `strand_bias_report.md` | How often is an error one-strand only? | It is the main veto: 53 of the 55 outliers labelled noise fail the strand test. |
| `spike_in.png` / `_report.md` / `_summary.tsv` | Would we find a real variant? | We planted the 16 known prostate homopolymer mutations into real reads. They are found in 29% of tumors at 5% of reads, 94% at 10%, and 100% from 15%. At 50% they are labelled inherited 99% of the time. |
| `pooled_msi.png` / `_report.md`, `msi_report.md`, `msi_scores.tsv` | Does any sample look mismatch-repair deficient (MSI)? | No. B340's extra deletions are on one strand, and barcode 018 is flagged in both runs. The test would catch 5% extra deletions in 74% of samples. |
| `catalog_cooccurrence_report.md` / `.tsv` | In 3,591 public prostate cancers, do homopolymer mutations come together? | Yes: 6 people with ≥ 2 vs ~1 expected. All 6 are hypermutated, so repeated hits point to MSI, not chance. |
| `needlestack_report.md` | Does a published caller agree? | Allele fractions correlate at r = 0.98. Of its 58 calls, 27 are in barcode 018 and 45 fail our strand test. |
| `two_cohort_report.md`, `cohort_validation.md` | Full output of the two-group rules and threshold sensitivity | Moving the threshold from 8 to 4 points changes tumor candidates from 3 to 10. None reaches high confidence. Only at 4 points does a second tumor (B375) appear. |

## Other analyses (Pavlo, in `results/<folder>/report.md`, written in Ukrainian)

| Folder | Finding |
|---|---|
| `ml/` + notebook 04 | **ML bonus.** Predicts each homopolymer's instability from sequence on held-out amplicons. Length explains most of it. Flanking sequence did not beat a length-only baseline on ALT but helped a little on GIAB HG002. |
| `unexpected/`, `motifs/` | Can sequence predict the unusual G×4 sites? A random forest finds 3 of 6 in the top 20, vs 0.4 by chance. Ion Torrent Hi-Q motifs add nothing. |
| `mechanisms/`, `strand_by_length/` | In five G×4 sites, the deletion rate depends on read direction, e.g. PDGFRA 87% on one strand vs 0.7% on the other. The same direction appears in tumor and blood. |
| `realign/` | Is it the aligner? No. BWA-MEM and minimap2 agree on length for all 4.9 M reads and keep the direction in 335/335 comparisons. |
| `tp53_reads/` | Two TP53 G×4 deletions appear together in the same read more often than chance, in 38/38 tumors. It is also seen on another panel. |
| `prjeb20222/` | Of 9 unusual ALT G×4 sites, 6 could be measured on another Ion AmpliSeq panel. Only TP53 repeats. |
| `c_orientation/`, `c_controls/` | On GIAB HG002 / HG003, CCCC loses a base more often in one orientation (76/92 and 27/38 sites). |
| `giab/`, `giab_neighbors/`, `hg003/`, `recurrence/`, `panel_ml/` | Transfer to GIAB: the sequence ranking beats base type on 13/19 held-out chromosomes. Knowing that the previous homopolymer in the read lost a base helps flag a false deletion. |
| `unrelated/` | Search for an unrelated-donor dataset with 4 matching runs. None was found. |
