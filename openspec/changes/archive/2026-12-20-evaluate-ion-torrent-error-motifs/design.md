## Context

The short10 experiment uses 295 usable ALT loci from results/ml/features.tsv joined to results/giab/folds.tsv by hg19 interval. Six meet tumor instability ≥0.10 across five amplicons. All six are among 59 G runs. Both tables and the outcomes have already been inspected.

## Goals / Non-Goals

Measure incremental ranking value at fixed review cost and test whether motif orientation tracks deletion asymmetry. Exclude clinical classification, production model selection, vendor probability calibration and external validation. Leave HG005 unopened.

## Decisions

1. Freeze the two [Torrent Suite tables](https://github.com/iontorrent/TS/tree/master/plugin/variantCaller/share/TVC/sse) locally under work/ml-review/sse by SHA-256. Hi-Q is primary because it motivated the question, making the analysis exploratory. Repeat separately with the older table to assess chemistry sensitivity.

   - ampliseqexome_germline_p1_hiq_motifset.txt (Proton Iv4) `1355d6e8b59a028f30609e0da4f8c83f4f634e32d29cc794d7a400977dc4a32c`
   - motifset.txt (Proton I) `6317f8aec492d01354269bf49946b4e1bd90041d090bc81809fb49d9d0db8324`

2. Read unique first-column patterns from non-comment rows. Numeric columns vary across versions. Anchor the repeated nucleotide and full decimal length at the target, align left suffix and right prefix with single-base dot wildcards. Repeat with swapped reverse-complemented flanks and complemented base. Count distinct matches per orientation. Fail on invalid patterns or insufficient required context with diagnostics. Compare semantics to [ErrorMotifs.cpp](https://github.com/iontorrent/TS/blob/master/Analysis/VariantCaller/Splice/ErrorMotifs.cpp) and document differences.

3. Reuse short10 preprocessing, class weights, forest settings and fixed five amplicon folds. M0 ties all lengths of four. M1 reproduces the sequence forest. M2 ranks by maximum directional count, a simple measure of pattern support. M3 adds both counts to M1 and refits within each training fold. Avoid merging separate review lists because their union changes cost. Also compare the G-only rule and rerank the same predictions within G4.

4. Primary comparison is M3 minus M1 pooled out-of-fold expected hits at 20. Share remaining slots equally across cutoff ties. Report AP, precision, recall, false reviews and four slots per fold. Repeat the paired difference across the existing 20 amplicon regroupings, reporting median, range and wins/ties/losses. Treat changes as split sensitivity. Report null or negative differences equally.

5. After ranking, join tumor length-three rows from results/hp_cohort_stats.tsv. For single-orientation matches subtract opposite-strand median AF from matched-strand median AF in percentage points. Report signs and median by orientation with all-site and below-threshold breakdowns. Include the forward/reverse imbalance among unmatched sites as a background check. A global reverse bias could create apparent agreement.

6. Freeze the previously screened 964 off-panel reference four-mers (≥1 kb from ALT targets). Use indexed ranges from SRR1767406 through SRR1767409 with per-run file sizes and verified indices. Cache separately for offline replay. Reuse the pilot counting and coverage rules (≥100 total, ≥25 each strand). Keep low coverage missing. Report 0, 1, 2, 3–4 runs at ≥10% only among complete loci, including stratification by motif and base. Compare repeat rates and rank agreement against run one for all available pairs. These pooled-preparation technical repeats are exploratory and separate from ALT training.

## Risks / Trade-offs

- Few positives and two TP53 sites in one amplicon → show per-locus weights and distinct amplicon counts.
- Unknown ALT chemistry and vendor training overlap → keep tables separate and avoid claims of independent validation.
- Strand asymmetry has multiple possible causes → distinguish one-base deletions from overall instability and leave biological origin unresolved.

## Migration Plan

After explicit HG002 retrieval, run offline into results/motifs only. Rollback removes the independent analysis outputs without replacing existing predictions or modifying the frozen inputs.
