## Why

The organisers provided raw Ion Torrent FASTQ only (38 tumor + 29 blood samples), no BAMs. Every downstream step of the
main problem — measuring homopolymer length per read, cohort noise statistics, noise/germline/somatic classification —
needs reads aligned to hg19. Alignment errors here are silent: they produce plausible but biased homopolymer
frequencies, so the step must ship with QC that proves the BAMs are fit for homopolymer analysis.

## What Changes

- Add a reproducible batch step that aligns every FASTQ in `BioHackathon_ALT_2026/{tumor,blood}/` to hg19 with
  `minimap2 -ax sr`, producing one coordinate-sorted, indexed BAM per sample with a read group carrying sample ID and
  group (tumor/blood).
- Keep all reads: no duplicate marking or removal (amplicon reads share start positions by design), no
  downsampling.
- Make the step idempotent and resumable: a sample whose BAM and index already exist is skipped.
- Add alignment QC per sample: total reads, mapping rate, on-target rate against the 210-amplicon panel, per-amplicon
  depth, and soft-clipping near homopolymers from the warm-up table.
- Add a one-off check of whether reads contain primer sequence (do read ends extend past amplicon edges?), which
  decides how edge homopolymers are treated later.
- Write a cohort QC summary and flag samples that fail thresholds, instead of silently dropping them.

## Capabilities

### New Capabilities
- `read-alignment`: aligning raw sample FASTQ to hg19 into per-sample BAMs, and the QC that certifies those BAMs for
  homopolymer analysis (mapping, on-target, depth, soft-clipping, primer presence).

### Modified Capabilities
<!-- none: no specs exist yet -->

## Impact

- New script under `scripts/` and outputs: BAMs in `work/bam/` (not in git, ~1–2 GB), QC tables in `results/`
  (small, tracked).
- Depends on the existing conda env `alt-hp` (minimap2, samtools, pysam) and the prebuilt index `work/hg19.mmi`;
  no new dependencies.
- Consumes `results/warmup_homopolymers.tsv` (soft-clip QC) and `OncoPanel_Hotspot_210_Designed.bed`.
- Runtime: on the order of an hour on the M2 Pro laptop (10 cores, 16 GB RAM); not measured on the full dataset yet.
- Out of scope: counting homopolymer lengths per read, cohort statistics and classification — separate changes that
  read these BAMs.
