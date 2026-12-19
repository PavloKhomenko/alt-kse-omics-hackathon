## Context

See `proposal.md` for motivation and `specs/read-alignment/spec.md` for the required behaviour. Facts from the EDA
notebook (`notebooks/01_eda.ipynb`) that shape the approach:

- 67 single-end Ion Torrent FASTQ files, ~7.3 GB in total: ~0.5 M reads per tumor sample, ~0.18 M per blood sample,
  median read length ~128 bp. Amplicons are 65–140 bp, so most reads span a whole amplicon.
- FASTQ files are sorted by genomic coordinate, apparently exported from aligned BAMs. This does not matter for
  alignment, but any subsampling must be strided over the whole file.
- The trial alignment of 2 samples with `minimap2 -ax sr` gave 97–99% mapped and 91–95% on-target reads.
- `work/hg19.mmi` (8 GB, `-x sr`) already exists, and the `alt-hp` conda env has minimap2 2.31, samtools 1.25 and
  pysam.
- The machine is an M2 Pro with 10 cores and 16 GB RAM, so one loaded index (~8–9 GB) uses over half of the memory.

## Goals / Non-Goals

**Goals:**
- The pipeline can be re-run from a clean checkout with two commands (align, then QC), and each command is
  restartable.
- QC numbers are cheap to recompute without re-aligning.

**Non-Goals:**
- Tuning aligner scoring for Ion Torrent. We use the defaults and let the soft-clip QC tell us whether tuning is needed.
- Base-quality recalibration, indel realignment, variant calling.
- Running on GPU or Colab (no GPU aligner applies; see the earlier evaluation).

## Decisions

**1. minimap2 `-ax sr` with the existing index, not bwa mem.**
The index already exists, and the trial alignment showed high mapping and on-target rates. bwa mem would need a
separate ~1 h index build and gives no known advantage for homopolymer indels.
*Fallback:* if the soft-clip QC (decision 6) shows systematic clipping at homopolymers, re-align a few samples with
`bwa mem` and compare.

**2. Align samples sequentially; minimap2 uses 8 threads.**
Two concurrent minimap2 processes would each load the 8 GB index and exceed 16 GB RAM.
*Alternative:* load the index once with `mappy` and stream all samples through it. That removes the index loading
time for each sample, but means writing our own SAM output code. We start with the CLI and measure the index load
time on the first sample; switch to mappy only if loading takes more than ~30% of the per-sample time.
*Measured on `IonXpress_001-B301` (task 1.4):* 25 s wall time, of which 15 s is index loading (65%). Peak RSS is
2.7 GB, not the 8–9 GB assumed above. The share is over the threshold, but the whole cohort is about 67 × ~20 s ≈ 25 min,
so mappy would save ~15 min at the cost of custom SAM code. Kept the sequential CLI.

**3. Alignment pipeline for one sample:**
`minimap2 -ax sr -t 8 --secondary=no -R '@RG\tID:<stem>\tSM:<stem>\tDS:<group>' hg19.mmi <fq>`
`| samtools sort -@ 2 -m 768M -o <stem>.tmp.bam`, then `samtools index`, then an atomic rename (index first, then the
BAM) to `work/bam/<stem>.bam`.
- `-a` emits unmapped reads, so the number of primary records equals the number of FASTQ reads.
- `--secondary=no` keeps one record per read, which simplifies counting; supplementary records stay and are filtered
  downstream.
- The `RG` line carries the sample ID (`SM`) and group (`DS`), as the spec requires.
- A sample is treated as done when `<stem>.bam` and `<stem>.bam.bai` both exist. Because files are renamed only after
  indexing, a final BAM path never holds a partial file. We do not use a separate `.done` marker; the rename already
  guarantees completeness.
- minimap2 and samtools stderr goes to `work/bam/<stem>.log`.
- No `samtools markdup`.

**4. QC is a separate script, parallel across samples.**
QC only reads BAMs, so it can run 8 pysam workers in parallel without the index in memory. The QC can then be changed
and re-run in minutes without re-aligning.

**5. Each read is assigned to one amplicon by its alignment midpoint**, consistent with the EDA. Neighbouring
amplicons can overlap. Counting with `samtools bedcov`/`count` would count a read in both, while midpoint assignment
counts each read once.
- Per-amplicon depth = number of primary, mapped reads with MAPQ ≥ 20 whose midpoint falls in the amplicon.
- On-target rate = assigned reads / mapped primary reads.

**6. Soft-clip QC.** For each homopolymer in `results/warmup_homopolymers.tsv` and each sample, count primary reads
overlapping the homopolymer ±5 bp. Among them, count those with a soft-clip whose boundary on the reference is within
5 bp of the homopolymer. The output is a long-format table (sample × homopolymer: n_reads, n_clipped), plus a summary
across the cohort for each homopolymer. An elevated cohort-wide fraction (> 5%) marks a homopolymer to inspect.

**7. Primer check.** For assigned reads, measure `amp.start − read.reference_start` and
`read.reference_end − amp.end`. Report, per sample, the share of reads that extend more than 5 bp beyond either amplicon
edge. A cohort median above ~20% means the reads carry primers. Primers are genomic sequence, so they align rather
than clip.

**8. Thresholds are constants at the top of the QC script:**
- mapping rate ≥ 90%;
- on-target rate ≥ 80%;
- at least 95% of amplicons with depth ≥ 100.

Each failed check adds its name to a `flags` column. The values are a first guess from the EDA and can be adjusted
without changing the spec.

**9. Outputs:**

| Path | Contents | In git |
|---|---|---|
| `work/bam/<stem>.bam` (+ `.bai`, `.log`) | alignments | no |
| `results/alignment_qc.tsv` | one row per sample: id, group, reads, mapped, on_target, depth median/min, n_amplicons_low, primer_overhang_frac, flags | yes |
| `results/amplicon_depth.tsv` | long format: sample × amplicon → depth | yes |
| `results/homopolymer_softclip.tsv` | long format: sample × homopolymer → n_reads, n_clipped | yes |

**10. Two scripts: `scripts/align_samples.py` and `scripts/alignment_qc.py`.** They differ in resources (one
memory-bound sequential job vs parallel I/O) and change for different reasons. A shared helper module is not worth it
yet: the only shared code is reading the panel BED, which is about 3 lines.

## Risks / Trade-offs

- **[RAM exhaustion: an 8 GB index plus sort buffers]** → samples run sequentially, sort memory is capped at
  2 × 768 MB, and the first sample is watched in Activity Monitor.
- **[Index loading dominates runtime]** → measure on the first sample; mappy fallback (decision 2).
- **[Aligner clips homopolymer indels at read ends, biasing toward the reference]** → soft-clip QC (decision 6);
  bwa mem cross-check on flagged samples (decision 1).
  *Outcome (task 4.3):* 23 of 448 homopolymers have a clipped fraction > 5% across the cohort; 17 of them are within
  5 bp of an amplicon edge. At the mid-amplicon ones (FGFR3 chr4:1803535, KDR chr4:55979611, NPM1 T×13), the clipped
  reads are all reverse strand and clipped at the left end, i.e. the read's 3' end. The clipped sequence is the
  flank with sequencing errors (e.g. KDR `CACTCCAGACGT` vs ref `CACTCCCAGACTGG`), and the homopolymer itself stays
  aligned. This is standard local-alignment trimming of a noisy read end, which bwa mem does too, so no bwa
  cross-check is needed. Consequence for the counting step: require several aligned flank bases on both sides, and
  exclude rather than count reads with a clip next to the homopolymer. These exclusions are strand-asymmetric, so
  report them per strand.
- **[Primers in reads]** → confirmed: the median read extends > 5 bp past an amplicon edge in ~46% of cases, so
  reads carry primer sequence. Homopolymers near amplicon edges (75 of 448 within 5 bp) need separate handling
  downstream.
- **[Disk usage]** → BAMs are expected at ~2–3 GB in total; 138 GB is free. Temporary `.tmp.bam` files are deleted on
  failure.
- **[Thresholds are arbitrary]** → samples are flagged, never dropped; downstream steps decide.
- **[Midpoint assignment mislabels reads that span two overlapping amplicons]** → affects only depth bookkeeping, not
  homopolymer counting, which works on reference coordinates.

## Migration Plan

Nothing to migrate: this is new and additive. Rollback = delete `work/bam/` and the three result tables.

## Open Questions

- Final threshold values. They can be adjusted after the first full QC run without changing the specs or the tasks.
