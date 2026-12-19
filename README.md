# ALT × KSE Omics Hackathon — homopolymer noise

Signal or noise? Find homopolymers in a 210-amplicon Ion Torrent cancer panel, measure how stable each one is
across samples, and classify variants as noise / germline / somatic. Task: `alt_task.pdf`.

## Layout
- `BioHackathon_ALT_2026/` — organisers' data (hg19, FASTQ, BED). Large files are not in git.
- `notebooks/01_eda.ipynb` — what is in the data and what it means for the pipeline.
- `scripts/warmup_homopolymers.py` → `results/warmup_homopolymers.tsv` — warm-up: all homopolymers ≥4 in the panel, ranked by length.
- `scripts/align_samples.py` → `work/bam/<sample>.bam` — all 67 FASTQ aligned to hg19 (minimap2 `-ax sr`), restartable.
- `scripts/alignment_qc.py` → `results/alignment_qc.tsv` (per sample: reads, mapped, on-target, depth, primer overhang, flags),
  `results/amplicon_depth.tsv` (sample × amplicon), `results/homopolymer_softclip.tsv` (sample × homopolymer).
- `scripts/count_homopolymer_lengths.py` → `results/hp_length_counts.tsv` (sample × homopolymer × strand × observed length → reads),
  `results/hp_read_filter.tsv` (sample × homopolymer × strand: eligible, counted and excluded reads by reason, with warm-up annotation).
  Length is measured anchor to anchor, so it does not depend on where the aligner placed the indel.
- `scripts/cohort_stats.py` → `results/hp_site_qc.tsv` (per homopolymer: usable/excluded, reasons, flags),
  `results/hp_cohort_stats.tsv` (site × group × allele: median/IQR allele fraction, per strand, instability),
  `results/hp_sample_alleles.tsv` (each sample's non-reference alleles against its group's background),
  `results/homopolymer_hotspots.bed` (ranked region list in the organisers' bedDetail format). Tumor and blood are separate backgrounds.
- `notebooks/02_cohort.ipynb` — cohort noise, excluded data and edge cases (amplicon edges, strand bias, long runs, replicates, outliers).
- `openspec/` — change proposals and specs (OpenSpec).
- `work/` — local intermediate files (minimap2 index, BAMs). Not in git.

## Setup
```bash
mamba env create -f environment.yml
conda activate alt-hp
minimap2 -x sr -d work/hg19.mmi BioHackathon_ALT_2026/hg19.fasta   # once, ~5 min, 8 GB
python scripts/warmup_homopolymers.py                                # seconds
python scripts/align_samples.py                                      # ~25 min on M2 Pro, 2.6 GB of BAMs; re-run resumes
python scripts/alignment_qc.py                                       # ~30 s
python scripts/count_homopolymer_lengths.py                          # ~2 min, 8 workers
python scripts/cohort_stats.py                                       # seconds
jupyter lab notebooks/01_eda.ipynb
```
