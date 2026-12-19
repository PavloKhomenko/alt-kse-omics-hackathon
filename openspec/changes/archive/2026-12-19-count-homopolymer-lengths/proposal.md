## Why

The main problem asks how consistently each homopolymer is reproduced among reads, per sample. That needs one
number per read: how long the run is in that read. Ion Torrent's errors are exactly ±1 base in homopolymers, and the
aligner places those indels ambiguously, so naive "count indels at this position" undercounts and misplaces them.
Every later step (cohort noise model, noise/germline/somatic classification, ML features) reads this table, so a
bias here propagates everywhere.

## What Changes

- Add a batch step that, for every BAM in `work/bam/` and every homopolymer in `results/warmup_homopolymers.tsv`,
  measures the observed run length in each read that spans it, and writes per sample × homopolymer × strand ×
  observed length read counts.
- Measure length between anchors (the reference bases just outside the run) in read coordinates, so the result does
  not depend on where the aligner put the indel inside the run.
- Count a read only when its alignment is trustworthy around the run: primary, MAPQ ≥ 20, several exactly matching
  flank bases on each side with no indel in them, and run bases that are all the homopolymer base.
- Keep the reads that were not counted visible: per sample × homopolymer × strand, how many reads were excluded and
  why (not spanning, soft-clipped next to the run, flank mismatch/indel, impure run).
- Report everything per strand, because the EDA showed the ±1 errors are strongly strand-biased.
- Carry the warm-up annotation (gene, amplicon, distance to edge, crosses edge) so homopolymers in primer regions can
  be treated separately downstream; they are counted, not dropped.

## Capabilities

### New Capabilities
- `homopolymer-read-lengths`: per-read observed homopolymer length at every panel homopolymer in every sample, with
  read-level filters, strand split and an accounting of excluded reads.

### Modified Capabilities
<!-- none: read-alignment requirements are unchanged; this step only reads its BAMs -->

## Impact

- New script `scripts/count_homopolymer_lengths.py`; outputs `results/hp_length_counts.tsv` and
  `results/hp_read_filter.tsv` (a few MB).
- Consumes `work/bam/*.bam` (from `read-alignment`) and `results/warmup_homopolymers.tsv`; reuses the soft-clip
  helper from `scripts/alignment_qc.py`. No new dependencies (pysam, pandas in `alt-hp`).
- Runtime: minutes on the M2 Pro with 8 workers; to be measured on one sample first.
- Out of scope: cohort statistics, background noise model, variant classification, bedDetail output — separate
  changes that read these tables.
