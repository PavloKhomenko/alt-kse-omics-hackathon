# Submission: warm-up and cohort stability

This folder holds the results for **Part 1 (warm-up)** and **Part 2 (how stable each homopolymer is across the cohort)**.

The files are copies of the files in `results/`. To rebuild the folder, run:

```
python scripts/make_submission.py
```

The variant classification (noise / germline / somatic) and the ML bonus are kept in `results/` and described in the main README.

Coordinates follow hg19. `start` is 0-based and `end` is exclusive, as in BED files.

## Part 1: warm-up (`part1_warmup/`)

| File | What it contains |
|---|---|
| `warmup_homopolymers.tsv` | All **448** homopolymers longer than 3 bases in the 210 amplicons, ranked from longest to shortest. Columns: rank, chrom, start, end, base, length, gene, amplicon, distance to the amplicon edge, 10-base flanks on each side, and a 1-based `region` string. |

Lengths in the panel:

| Length | 4 | 5 | 6 | 7 | 8 | 13 | 14 |
|---|---|---|---|---|---|---|---|
| Sites | 311 | 96 | 25 | 9 | 5 | 1 | 1 |

- The two longest sites are ERBB4 A×14 and NPM1 T×13.
- Every site has a gene name.

## Part 2: stability across the cohort (`part2_cohort_stability/`)

Samples:
- 38 tumors (run 368OW)
- 29 blood samples (run P897M)

The two groups come from different people and different sequencing runs, so their statistics are always kept separate.

Read length is measured from the fixed base before the run to the fixed base after it (anchor to anchor). This means the result does not depend on where the aligner placed an insertion or deletion.

| File | What it contains |
|---|---|
| **`homopolymer_hotspots_strict.bed`** | **The main submission file.** It uses the same 6-column bedDetail format as `Homopolymer_Hotspots_Example.bed`. Each line is one observed length allele of one homopolymer, e.g. `REF=TTTTTTTT;OBS=TTTTTTT`. Lines are ranked by tumor instability, with excluded sites at the end. |
| `homopolymer_hotspots.bed` | Same lines and order, plus the reference-length line and 11 extra columns of cohort statistics: median and IQR allele fraction per group, number of samples above background, instability per group, status, and notes. |
| `least_stable_sites.tsv` | One row per homopolymer, ranked by tumor instability: instability in each group, the most common wrong length and its median share, and the QC status. **Use this file to see quickly where the panel is least stable.** |
| `hp_cohort_stats.tsv` | One row per site × group × observed length: number of samples, median and quartile allele fraction (overall and per strand), samples above background, and instability. |
| `hp_sample_alleles.tsv` | **Per sample and per variant:** depth, alt reads and allele fraction (overall and per strand), and how far each value is from its own group's background. |
| `hp_length_counts.tsv` | Raw counts behind everything else: sample × homopolymer × strand × observed length → reads. |
| `hp_site_qc.tsv` | Which sites are usable (421) and which are excluded (27), with reasons, plus strand-balance flags. |
| `hp_read_filter.tsv` | For each sample, homopolymer and strand: how many reads were eligible, counted and removed, and why. |
| `alignment_qc.tsv`, `amplicon_depth.tsv` | For each sample: reads, mapping rate, on-target rate and depth, plus depth for each sample × amplicon. |

**Instability** is the median, across samples in a group, of the share of reads that do not show the reference length.

### Short interpretation

- **Instability grows with length.** Median instability by homopolymer length (tumor / blood):

  | Length | Usable sites | Tumor | Blood |
  |---|---|---|---|
  | 4 | 295 | 1.4% | 2.9% |
  | 5 | 92 | 3.8% | 5.8% |
  | 6 | 22 | 9.1% | 12.1% |
  | 7 | 8 | 17.1% | 19.9% |
  | 8 | 4 | 30.3% | 32.4% |

- **The blood run is noisier.** 91% of sites are less stable in blood than in tumor, even though tumors were sequenced deeper. Thinning tumors down to blood depth does not remove the gap, so the run causes it, not the depth.
- **The least stable sites:**
  - ATM T×8 (chr11:108204734): 51% of tumor reads have the wrong length
  - PDGFRA G×4: 42%
  - a second ATM T×8: 38%
  - TP53 G×4 (chr17:7579410): 26%
  - ATM T×6: 25%
  - STK11 G×4: 25%

  In all of them the most common wrong length is one base shorter.
- **Some short G×4 runs are unstable on one strand only.** PDGFRA, TP53 and STK11 are much worse than their length predicts, and most of their errors come from one strand (flags `strand_artifact` / `single_strand`). This is a known sequencing artifact, not biology.
- **Excluded sites (27):**
  - 22 are too close to a primer
  - 10 have low depth
  - 2 are too long to measure (ERBB4 A×14, NPM1 T×13)

  Some sites have more than one reason. Four excluded sites have no measurable reads at all (IDH1, FGFR3 C×7, NPM1, SMO), so they do not appear in the BED files.
