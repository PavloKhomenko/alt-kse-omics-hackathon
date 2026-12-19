## Context

The classification TSV contains observed alternative lengths only. Ranking a blood sample using this table alone omits covered samples with zero support. Notebook 02 also precedes classification and must remain runnable independently.

## Goals / Non-Goals

**Goals**

Make every claim traceable to a measurement, its denominator and its limitations. Keep the Ukrainian interpretation readable without inspecting notebook code.

**Non-Goals**

No reclassification, identity inference, clinical diagnosis, new sequencing analysis, changes to shared result files or ML development.

## Decisions

1. Use site QC as the region inventory in 02. Join distinct BED intervals by chromosome, start and end. Explain missing rows with the counted-depth table and QC reasons. Adding artificial length observations would distort allele counts. Show NPM1 as unmeasurable and ATM as measurable but strand-biased.
2. Use descriptive similarity for B351 and B355 until documented verification exists. In 02 discuss only technical patterns and defer origin to 03. A similar name or high correlation can arise without a verified relationship.
3. In 03 derive candidates from the saved label. For each interval and exact observed length, join all blood sample depths from hp_read_filter.tsv to hp_length_counts.tsv by sample, interval and strand. Check count totals against depth before filling absent alleles with zero. Rank pooled fractions at total counted depth ≥100 using one plus the number strictly greater. Keep ties, show eligible N and flag either strand below 25. A zero-depth strand has undefined fraction. Include all eligible blood samples to contextualize the post hoc VP_3434 comparison.
4. Reuse noise_rules across the existing 3, 4, 5, 6 and 8 percentage point margins. Show the union of passing observations keyed by full sample, interval and observed length. Keep the model and primary labels fixed. Aggregate counts alone obscure borderline cases such as PIK3CA.
5. End each case with observation, plausible alternatives and missing evidence. Consider run metadata for shared technical patterns, verified normal tissue for origin and independent confirmation for ambiguous signals. Missing or filtered population entries supply no reliable frequency.

## Risks / Trade-offs

- Selection after seeing B340 → report descriptive ranks only. A shared index cannot demonstrate contamination, pairing or a batch effect.
- Read filtering can hide complex alleles → state that fractions refer to retained reads and compare rejection reasons at problematic sites.
- Cohort changes can invalidate narrative → derive figures from tables and label current-data checks separately from general invariants.

## Migration Plan

Execute 02 then 03 offline against existing results and review rendered conclusions alongside README. Reverting the notebook and README changes restores the prior report without regenerating any input.
