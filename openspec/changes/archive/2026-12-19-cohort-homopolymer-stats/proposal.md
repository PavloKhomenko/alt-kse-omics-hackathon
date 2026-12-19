## Why

The task asks for regions ranked by how unstable they are across the cohort, in the bedDetail format of
`Homopolymer_Hotspots_Example.bed`, and the classification step needs a per-site, per-group noise background to compare
each sample against. Exploring `hp_length_counts.tsv` showed that a naive cohort average would be wrong, because part of
the data does not measure the patient's DNA or cannot be measured on this platform:

- Tumor and blood were sequenced on different chips, and blood shows about twice the homopolymer error of tumor at every
  run length (median 2.8% vs 1.4% for 4-mers, 21% vs 17% for 7-mers). Blood cannot serve as the noise background for
  tumor.
- In the 22 homopolymers that cross an amplicon edge, 84% of reads do not span the run. The reads that do span it start
  in the primer, so they read primer sequence, not the patient's.
- ERBB4 A×14 and NPM1 T×13 show the reference length in only 4–11% of reads. Ion Torrent cannot resolve them.
- 16 homopolymers (the STK11 and FGFR3 amplicons, KIT, PIK3CA, ERBB4) have < 10% of reads on one strand, so a strand
  check is impossible there. Some sites fail on one strand only and in every sample (PDGFRA G×4: 87% wrong length on
  reverse, 1% on forward; TP53 G×4: 48% vs 1%): systematic artefacts, not variants.
- Single samples stand out from their group's background on both strands (PTEN A×6→A×7 in blood VP_4251 at 52%, with a
  2.7% background, which looks germline; NOTCH1 G×4→G×5 in tumor B340 at 31%, with a 1.4% background). The cohort table
  must surface such samples, not average them away.

## What Changes

- Add a step that turns per-sample length counts into cohort statistics per homopolymer and observed-length allele,
  computed separately for tumor and blood, with per-strand values.
- Add site QC: give each homopolymer a status (usable / excluded) and the reasons, using explicit rules for primer-edge
  runs, too-long runs, low depth and single-strand coverage. Add a per-site flag for systematic strand artefacts.
  Excluded sites stay in the outputs with their reason. They are not deleted.
- Add a per-sample × site × allele table with the sample's allele fraction (pooled and per strand) next to its group's
  background, as input for classification.
- Write the ranked region list in bedDetail form (`REF=…;OBS=…;ANCHOR=…`, amplicon name) with cohort statistics in extra
  columns.
- Add `notebooks/02_cohort.ipynb`, which shows the exclusion funnel, the batch effect, the amplicon-edge behaviour,
  strand bias, the long-run problem, the instability ranking and the odd samples/sites, each with a plot and a short
  interpretation in Ukrainian.

## Capabilities

### New Capabilities
- `cohort-homopolymer-stats`: site QC, per-group cohort noise statistics, per-sample allele fractions against the
  background, and the ranked bedDetail region list.

### Modified Capabilities
<!-- none: homopolymer-read-lengths is consumed as is -->

## Impact

- New `scripts/cohort_stats.py`. Outputs: `results/hp_site_qc.tsv`, `results/hp_cohort_stats.tsv`,
  `results/hp_sample_alleles.tsv`, `results/homopolymer_hotspots.bed`. New `notebooks/02_cohort.ipynb`.
- Consumes `results/hp_length_counts.tsv`, `hp_read_filter.tsv`, `warmup_homopolymers.tsv`, `alignment_qc.tsv`. No new
  dependencies, no BAM access, runs in seconds.
- Out of scope: the noise/germline/somatic decision, population-frequency lookup, ML. That is the next change, which
  reads `hp_sample_alleles.tsv`.
