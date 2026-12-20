## Context

ENA PRJEB20222 has 89 records versus 80 patients reported at https://www.jcancer.org/v09p0998.htm. Use sample-level wording and audit duplicates.

## Goals / Non-Goals

Test external technical concordance. No clinical calls, donor independence assumptions or training.

## Decisions

- First eight distinct samples by run accession, one verified run per sample. Align locally as ALT hg19. Expand if at least four pilot samples each cover at least five of nine sites with ≥25 counted reads per strand, or at least four cover RET with ≥25 reads per strand spanning rs1800861. This pragmatic gate depends only on coverage.
- Report all 448 sites. For replication use ≥10 eligible samples, median per-sample reverse minus forward one-base deletion fraction, same sign and magnitude ≥10 percentage points. Show pilot and full counts.
- Check nearby biallelic markers across nine hits with read support on both strands and explicit quality and depth filters. Compute within-sample T minus G at RET per strand and distinguish exploratory markers. No genotype imputation.
- Freeze results/recurrence/alt_scores.tsv. Evaluate combined and base_rate on overlapping four-mers with ≥10 samples at depth ≥100. Define positive as median nonreference fraction ≥10%. Report tie-aware hits at 20, eligible and positive counts. Mark unsupported comparisons unavailable.

## Risks / Trade-offs

Different primers, FFPE, unknown donor links and run effects limit transfer. Pilot is included in pooled results. Keep read-level data local and track only aggregates and public manifest.
