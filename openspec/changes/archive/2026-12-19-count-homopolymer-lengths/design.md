## Context

See `proposal.md` for motivation and `specs/homopolymer-read-lengths/spec.md` for the required behaviour. Facts that
shape the approach:

- 67 coordinate-sorted, indexed BAMs in `work/bam/` (`read-alignment`), read group `SM` = sample, `DS` = group.
  Median depth per amplicon: tumor ~2077, blood ~667. One sample (IonXpress_020-B343) is QC-flagged for low on-target
  rate; it is processed like the rest and the flag is applied downstream.
- 448 homopolymers (≥ 4 bases) in `results/warmup_homopolymers.tsv`, 0-based half-open `start`/`end`, maximal runs, so
  the reference bases at `start - 1` and `end` always differ from the run base.
- The EDA notebook already prototyped the anchor measure (`hp_lengths`) on two trial BAMs and found the expected
  picture: 7–8-mers at 55–83% reference length, ±1 errors strongly strand-biased.
- Alignment QC found 23 homopolymers with > 5% of reads soft-clipped near the run, all on the reverse-strand read 3'
  end and mostly at amplicon edges. Reads are not primer-trimmed (46% overhang an amplicon edge by > 5 bp).

## Goals / Non-Goals

**Goals:**
- One pass over each BAM producing small tables that every later step reads, so cohort statistics and models never
  touch BAMs.
- The counted/excluded split is visible, so a later "this homopolymer is noisy" can be told apart from "this
  homopolymer lost half its reads to filtering".

**Non-Goals:**
- Base-quality or flow-signal filters. Ion Torrent base qualities inside runs are poorly calibrated, and the
  organisers provided no flow values; the noise model will absorb this.
- Deciding which homopolymers or samples to drop. This step measures; the cohort step decides.
- Assigning reads to amplicons. The homopolymer's amplicon comes from the warm-up table.

## Decisions

**1. Anchor-to-anchor length from the aligned pairs, generalising the EDA prototype.**
For each read, map reference positions to read positions with `get_aligned_pairs(matches_only=True)`; observed length
= `q[end] - q[start-1] - 1`. This is independent of indel placement inside the run (left- vs right-aligned) because the
anchors lie outside it.
*Alternative:* sum CIGAR I/D operations overlapping the run. Rejected: minimap2 can place a run's indel one base
outside the run interval, and an insertion at the boundary belongs to neither side unambiguously.
*Alternative:* `samtools mpileup` indel calls. Same placement problem, and no per-read purity check.

**2. Flank of 3 bases per side, matching and contiguous.**
Positions `start-3 .. start-1` and `end .. end+2` must be aligned with read bases equal to the reference, and their
read positions must be consecutive (which rules out insertions inside the flank; deletions show up as missing
reference positions). Three bases is enough to pin the run in a ~128 bp read while losing few reads at edge
homopolymers; one base (the EDA prototype) let a misaligned run end pass as a length change.
*Alternative:* 5 bases. Would exclude more reads at the 67 homopolymers within 5 bp of an amplicon edge for little
gain; easy to raise later, the constant is in one place.

**3. One outcome per read, first failing check wins.**
Order: not spanning → soft-clipped (reuse `clipped_near` from `alignment_qc.py`, 5-base window) → flank mismatch or
indel → impure run → counted. Soft-clip is checked before the flank because a clipped read usually also fails the
flank, and the clip is the more informative reason (it is the known reverse-strand artefact).
"Not spanning" means the alignment does not cover the flank window and has no clip boundary near it.

**4. Iterate homopolymers, fetch reads per homopolymer.**
For each sample, `bam.fetch(chrom, start - 3, end + 3)` per homopolymer, filter primary/MAPQ ≥ 20, classify. A read
covering two nearby homopolymers is simply visited twice. With ~2000 reads × 448 homopolymers per tumor sample this
is roughly 1 M read visits per sample; `get_aligned_pairs` on a 128 bp read costs tens of µs, so a few seconds to a
minute per sample. Samples run in a `multiprocessing.Pool(8)`, as in the alignment QC.
*Alternative:* one linear pass per BAM with an interval lookup per read. Faster in theory, more code; not needed at
this size.

**5. Two long-format TSVs.**
- `hp_length_counts.tsv`: `sample, group, chrom, start, end, base, ref_length, strand, length, n`. Only lengths
  observed at least once.
- `hp_read_filter.tsv`: `sample, group, chrom, start, end, base, ref_length, gene, amplicon, dist_to_edge,
  crosses_edge, strand, n_eligible, n_counted, n_not_spanning, n_clipped, n_flank, n_impure`. Every
  sample × homopolymer × strand, zeros included.
Long format joins directly to the warm-up table and pivots easily into the bedDetail `REF/OBS` rows later.
Rows sorted by sample, chrom order of the warm-up table, start, strand, length, so re-runs are byte-identical.
*Alternative:* one wide table with length columns. Rejected: the set of lengths differs per homopolymer.

**6. Self-check on synthetic reads.**
Build `pysam.AlignedSegment` objects in memory over a tiny synthetic reference (CIGAR + sequence) for: reference
length, 1-base deletion at the first and at the last base of the run, 1-base insertion, whole-run deletion, flank
insertion, impure run, soft-clip next to the run, read ending in the flank. Assert outcome and length for each.
Runs before any BAM is opened.

**7. Validation against the data, not only the self-check.**
- Same homopolymer, same sample as the EDA trial table: KDR A×7 del1 fraction should land near the EDA values
  (14–17%), noting the EDA used a 100 k-read subsample and a 1-base flank.
- Technical replicates (B351_26/27, B355/B355_2): per-homopolymer reference-length fractions should agree closely.
- One homopolymer spot-checked against `samtools view` + manual count of run lengths in raw read sequence.
- Strand bias should reappear (forward vs reverse del1 at the KDR homopolymer).

## Risks / Trade-offs

- [Mismatch-anchored reads are excluded, so a true SNV at the anchor base is invisible here] → it is outside the
  homopolymer question; the flank count tells how many reads were lost to it.
- [Edge homopolymers measure primer sequence, not template, in reads from the amplicon whose primer covers them] →
  counted but carried with `crosses_edge`/`dist_to_edge`; the cohort step treats them separately.
- [Soft-clip exclusion is strand-asymmetric, so per-homopolymer depth differs by strand] → per-strand counts and
  exclusion columns make this explicit rather than hiding it in pooled fractions.
- [A real germline indel next to the run fails the flank check and looks like lost depth] → `n_flank` per sample makes
  such a site stand out (high in some samples, ~0 in others).

## Measured

- Runtime: 13 s for one tumor sample (`IonXpress_001-B301`), 108–112 s for all 67 with 8 workers, ~100 MB RSS per
  worker. The per-homopolymer fetch (decision 4) is fast enough.
- Cohort outcomes: 90.3% counted, 5.6% not spanning, 2.5% flank, 0.9% clipped, 0.8% impure.
- KDR A×7 (chr4:55979651) in B301: del1 15.1% pooled (EDA 14–17%), forward 65% vs reverse 4.8%, so the strand bias
  reproduces. A regex count on raw read sequence gives the same 445/2331/130 reads at lengths 6/7/8.
- Replicates: per-homopolymer reference-length fraction, Pearson 0.98 (B351_26/27) and 0.94 (B355/B355_2), median
  absolute difference 0.005. The one large outlier is STK11 G×4 chr19:1221245 (0.44 vs 0.75, almost only reverse-strand
  reads, GC-rich amplicon): a per-sample run-to-run effect that the cohort step must tolerate, not a counting bug.
- Lowest cohort reference-length fractions: ERBB4 A×14 (0.04), NPM1 T×13 (0.11), then the ATM T×8 runs (0.52–0.63).
  Two G×4 runs (chr4:55144123, chr17:7579409) are also low; worth a look in the cohort step (possible germline
  variants nearby).
