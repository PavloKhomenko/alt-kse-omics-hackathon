## 1. Length measurement core

- [x] 1.1 Create `scripts/count_homopolymer_lengths.py`: constants at the top (MIN_MAPQ 20, FLANK_BP 3, CLIP_WINDOW 5, WORKERS 8), fail fast with a message naming the producing script if `work/bam/*.bam` or `results/warmup_homopolymers.tsv` is missing
- [x] 1.2 Implement per-read classification for one homopolymer: not spanning → soft-clipped (reuse `clipped_near` from `alignment_qc.py`) → flank mismatch/indel (3 matching, contiguous bases per side) → impure run → counted with anchor-to-anchor length
- [x] 1.3 Add the assert-based self-check on synthetic `pysam.AlignedSegment` reads (reference length, 1-base deletion at run start and at run end, 1-base insertion, whole-run deletion, flank insertion, impure run, soft-clip next to the run, read ending in the flank); run it before any BAM is opened

## 2. Per-sample and cohort run

- [x] 2.1 Per sample: fetch reads per homopolymer, skip secondary/supplementary/unmapped/MAPQ < 20, tally outcomes and lengths per strand
- [x] 2.2 Run on one tumor sample (`IonXpress_001-B301`) only; record wall time and check counted + excluded = eligible for every row
- [x] 2.3 Run all 67 samples with 8 workers; write `results/hp_length_counts.tsv` and `results/hp_read_filter.tsv` sorted deterministically, the filter table carrying the warm-up annotation (gene, amplicon, dist_to_edge, crosses_edge) and zero rows
- [x] 2.4 Print a short summary: rows per table, cohort counted share per exclusion reason, the 10 homopolymers with the lowest reference-length fraction

## 3. Verification and docs

- [x] 3.1 Check table shape and invariants: 67 × 448 × 2 rows in the filter table; per key, summed counts equal `n_counted`; re-run gives byte-identical files
- [x] 3.2 Compare KDR A×7 in `IonXpress_001-B301` with the EDA trial (del1 ~14–17%, forward ≫ reverse) and note any difference caused by the stricter flank
- [x] 3.3 Compare technical replicates (B351_26 vs B351_27, B355 vs B355_2): correlation of per-homopolymer reference-length fractions
- [x] 3.4 Spot-check one homopolymer by counting run lengths in raw read sequences from `samtools view` and comparing with the table
- [x] 3.5 Update `README.md` with the command, measured runtime and the two output tables
