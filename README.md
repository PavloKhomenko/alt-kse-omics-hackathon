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
- `scripts/classify_homopolymer_variants.py` → `results/hp_variant_classification.tsv` and `results/hp_population_annotations.tsv`.
- `notebooks/03_classification.ipynb` — classification summary, case studies, threshold sensitivity, and a comparison with a beta-binomial noise model.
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
python scripts/classify_homopolymer_variants.py                       # uses the saved gnomAD annotations
jupyter lab notebooks/01_eda.ipynb
```

## Variant classification

With an existing environment, use `mamba env update -f environment.yml` to pick up SciPy. The default run reuses
the checked-in gnomAD lookup table and can run offline. To refresh lookups from the original GRCh37
[gnomAD genomes v2.1.1 sites VCF](https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/genomes/gnomad.genomes.r2.1.1.sites.vcf.bgz)
into a separate cache, run:

```bash
mkdir -p work
curl -fL -o work/gnomad.genomes.r2.1.1.sites.vcf.bgz.tbi \
  https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/genomes/gnomad.genomes.r2.1.1.sites.vcf.bgz.tbi
python scripts/classify_homopolymer_variants.py \
  --population-cache work/hp_population_annotations.tsv \
  --gnomad-index work/gnomad.genomes.r2.1.1.sites.vcf.bgz.tbi
jupyter nbconvert --to notebook --execute --inplace notebooks/03_classification.ipynb
```

The classification TSV has one row per sample, locus and observed length. The `dp_*`, `alt_*` and `af_*`
fields record strand evidence. `controls_*`, `median_*` and `q75_*` describe the same-group background after
holding out the target donor. `tail_*` records exploratory per-strand beta-binomial predictive tails.
The technical decision is in `noise_assessment` and `noise_reason`. The `label` and `origin_reason` fields
report the final classification. Population lookup statuses distinguish filtered records, missing records,
unavailable lookups and alleles outside the shortlist.

The BAM check left tumor–blood pairing unresolved. To supply verified pairs, pass `--pairs` with TSV columns
`tumor`, `blood` and `evidence`. For separately verified technical replicates, pass `--replicates` with
`sample`, `replicate_group` and `evidence`. Use the full sample IDs from the input TSV. The notebook reports
cohort concordance between the methods and a separate synthetic calibration check. Tumor origin labels
remain candidates when matched-normal evidence is unavailable.
