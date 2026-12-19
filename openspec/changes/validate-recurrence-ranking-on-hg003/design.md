## Context

HG003 is HG002's father. The [GIAB manifest](https://github.com/genome-in-a-bottle/giab_data_indexes/blob/master/AshkenazimTrio/alignment.index.AJtrio_IonTorrent_exome_TMAP_GRCh37_07292015) lists SRR1767411, SRR1767414, SRR1767415 and SRR1767417. The earlier single-run pilot hardcodes HG002 in benchmark handling.

## Goals / Non-Goals

Test frozen rankings on another donor and describe recurrence agreement at the same positions. Exclude model selection, refitting, new regions, clinical conclusions and HG005.

## Decisions

1. Before HG003 observations, verify results/recurrence/hg_scores.tsv against freeze.json from commit 5fb9c0a. Pin all five held-chromosome scores at 964 loci. Primary analysis uses the 902 complete HG002 sites with complete eligible HG003 measurements. Describe coverage losses and evaluate all eligible HG003 sites as sensitivity.
2. Verify donor identity, four comparable runs, assembly and indexed access before downloading ranges. Require HG003 GRCh37 v4.2.1 high-confidence reference status over the repeat and three-base flanks using the HG003 sample field. Exclude ambiguous genotypes. Cache verified resources under work/hg003. Reuse read counting without modifying any frozen source files.
3. Require ≥100 counted reads and ≥25 per strand per run. Define recurrent as ≥10% instability in at least three of four eligible runs. Show paired donor outcomes, prevalence and missing reasons. Keep incomplete runs missing.
4. Compare combined against HG002 training base prevalence using mean within-chromosome AP difference, 2,000 paired resamples with seed 2026, wins and omitted chromosomes. Report sequence-only and motif-only controls, pooled AP and expected hits at 20 with fractional ties. Repeat on HG002 over the matched subset.
5. Pursue unrelated-donor replication if the primary difference is positive, a majority of evaluable chromosomes improves and pooled hits exceed base prevalence. Otherwise investigate differences in coverage and run-level noise first. If the four runs or metrics are unavailable, report insufficient evidence.

## Risks / Trade-offs

Shared family, chemistry and selection of regions by HG002 limit generality. A positive result supports further testing. The older benchmark helper assumes HG002, so add explicit wrong-donor tests.
