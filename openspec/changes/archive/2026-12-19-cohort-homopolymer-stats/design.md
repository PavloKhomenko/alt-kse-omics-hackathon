## Context

See `proposal.md` for the findings that motivate this change and `specs/cohort-homopolymer-stats/spec.md` for the
outputs. Inputs come from `homopolymer-read-lengths`: `hp_length_counts.tsv` (164 k rows) and `hp_read_filter.tsv` (60 k
rows), plus the warm-up and alignment-QC tables. Everything fits in memory. The step runs in seconds and needs no BAMs.

Numbers from the exploration (tumor unless stated):
- Zones: 269 interior, 112 within 5–20 bp of an amplicon edge, 45 within < 5 bp, 22 crossing. No homopolymer lies in two
  amplicons, so there is no double counting from overlaps.
- Crossing runs lose 84% of reads as not spanning. Runs within < 5 bp of the edge lose 1.3% to soft-clipping (interior: 0.1%) and
  have slightly higher 6-mer error (0.11 vs 0.078). They stay usable and are flagged.
- Per-sample median error over interior runs: tumor 0.018–0.022, blood 0.035–0.041. The groups do not overlap, and the
  spread within each group is tight, so this is a batch effect, not sample quality.
- Low depth: 33 sites have a blood median < 100 counted reads (tumor: 9). Two sites, IDH1 chr2:209113097 and SMO
  chr7:128850444, have ≤ 12 even in tumor (both cross an edge).
- The reverse strand is noisier for long runs (median err_f − err_r: −0.05 for 7-mers, −0.25 for 8-mers), but individual
  sites go both ways (KDR A×7: forward 75%, reverse 10%).

## Goals / Non-Goals

**Goals:**
- Exclusion and flag rules that the notebook can justify with a plot each, applied in one place.
- Outputs that the classification step can consume without touching length counts again.

**Non-Goals:**
- A statistical noise model (beta-binomial, p-values). The classification change owns that. Here we use medians and
  percentiles.
- Population frequencies (gnomAD/dbSNP lookups). Next change.

## Decisions

**1. Separate tumor and blood backgrounds.**
The batch gap (2× error) is larger than most variant signals near background. Pooling would inflate tumor background and
hide tumor variants. *Alternative:* normalise blood to tumor with a per-length factor. Rejected: the factor differs by
site and strand. Two backgrounds are simpler and honest.

**2. Exclusion rules versus flags.**
Exclude only what cannot measure the patient (`primer_edge`) or cannot be measured (`too_long`, `low_depth`). Everything
that is measurable but tricky (`single_strand`, `strand_artifact`, `near_edge`) is flagged. The classifier needs those
sites, for example to call a strand-only allele "noise" with a reason.
Threshold for `too_long`: ≥ 10. The panel's longest usable runs are 8-mers (52–76% reference length). Nothing lies
between 8 and 13, so any cut-off from 9 to 13 gives the same result.
`low_depth`: fewer than half the tumor samples reach 100 counted reads. A thin blood group only adds the flag
`low_depth_blood`. *Revised during implementation:* the first version excluded a site when either group was thin, which
excluded 21 sites, 18 of them well covered in tumor (EGFR, ERBB2, RB1, ATM, STK11, NPM1). Tumor is the classification
target and has its own background, so blood depth must not remove tumor sites. One status per site is kept; per-group
sample counts are in the stats table.

**3. Allele fraction = reads at that observed length / counted reads, per sample.**
Statistics over samples use only samples with ≥ 100 counted reads at the site. A missing allele in a sample with enough
depth counts as fraction 0, so medians are not biased upward by only listing samples where an allele appears.

**4. Strand-artefact flag from pooled tumor reads.**
|ref_frac_fwd − ref_frac_rev| > 0.3 on pooled tumor counts catches PDGFRA G×4 (0.86), TP53 G×4 (0.47, 0.34), PIK3CA
T×6 and KDR A×7, not ordinary 6–7-mer strand differences (median ~0.05). Pooled counts are stable even when per-sample
strand depth is low.

**5. bedDetail output.**
Columns 1–6 copy the example: `name` = `<gene>_<chrom>_<start+1>`, because there is no COSMIC ID for every run;
`ANCHOR` = the last base of `left_flank`; `OBS` = the run base repeated `length` times. Extra tab columns: tumor and
blood median fraction, tumor IQR, tumor samples above background, instability, status, reasons/flags. The track header
line matches the example's style.

**6. Notebook built by a generator script, kept out of git.**
As with `01_eda.ipynb`, the notebook is written with `nbformat` from a scratch script and executed in place with
`nbconvert`, so cells and outputs are committed and the generator is not. Plots use matplotlib only. Each section is
question → figure → 2–4 sentence interpretation in Ukrainian.

**7. Self-check.**
Asserts on hand-made inputs: the QC rule function on four synthetic site summaries (crossing, long, single-strand,
strand artefact), and `REF/OBS/ANCHOR` formatting for reference, deletion, insertion and whole-run deletion.

## Risks / Trade-offs

- [Medians hide a minority of samples with a real variant] → the `n_above_bg` column and the per-sample table keep them
  visible. Ranking is by instability (noise), which is what the task asks for.
- [Thresholds (100 reads, 10%, 0.3, ≥ 10) are hand-picked from one cohort] → each comes with a notebook plot showing
  where it cuts, and they are constants at the top of the script.
- [Germline variants inflate a site's background if common in the cohort] → the median is robust while fewer than half
  the samples carry the variant. The notebook lists sites with many above-background samples (e.g. ATM T×8) for the
  classification step to check against population frequencies.
