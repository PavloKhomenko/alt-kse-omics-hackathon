# ALT × KSE Omics Hackathon — homopolymer noise

**Signal or noise?** Ion Torrent miscounts runs of identical bases (`AAAAAA` → `AAAAA` / `AAAAAAA`). We find every
homopolymer in a 210-amplicon cancer panel, measure how stable each one is across samples, and decide for every
length variant whether it is **sequencing noise**, an **inherited (germline) variant** or a **tumor (somatic) mutation**.
Task: `alt_task.pdf`.

## The question, on one homopolymer

```
Reference:   …C AAAAAA G…            1,000 reads in one sample
             AAAAAA   (6, reference)  900 reads
             AAAAA    (5, −1)          80 reads   ← variant: where does it come from?
             AAAAAAA  (7, +1)          20 reads   ← variant
```

| Origin | What it looks like across samples |
|---|---|
| Sequencing noise | similar fraction in **every** sample (tumor and blood), often on **one strand** only |
| Germline (inherited) | **~0%, ~50% or ~100%** depending on the person, both strands |
| Somatic (tumor) | **one or a few tumors** clearly above all others, absent from blood, both strands, reproduced in a replicate |

## Data

| | Samples | Reads / sample (median) | Depth / amplicon (median) | Who |
|---|---|---|---|---|
| Tumor | 38 (36 patients; B351 and B355 sequenced twice) | 515 k | 2,077 | prostate cancer, men |
| Blood | 29 | 162 k | 667 | whole blood, unrelated women without blood cancer |

Panel: 210 amplicons (~117 bp) in 50 cancer genes, hg19, chr1–22 only. Tumor and blood ran on different chips
(`368OW` vs `P897M`) and use the same primers (read ends identical in ≥ 96% of amplicons), so the groups differ in noise
**level** (blood ~2×) but not in **where** noise occurs. Every background is computed per group. Blood is not a matched
normal: it is a "no prostate tumor DNA" reference.

## Pipeline

```mermaid
flowchart TD
    subgraph IN[Organisers' data]
        FQ[67 FASTQ<br/>38 tumor + 29 blood]
        REF[hg19.fasta]
        BED[Panel BED<br/>210 amplicons]
    end

    BED --> W[warmup_homopolymers.py<br/>find runs ≥ 4]
    REF --> W
    W --> WT[(warmup_homopolymers.tsv<br/>448 homopolymers)]

    FQ --> AL[align_samples.py<br/>minimap2 → BAM]
    REF --> AL
    AL --> BAM[(work/bam/*.bam)]
    BAM --> QC[alignment_qc.py]
    QC --> QCT[(alignment_qc.tsv)]

    BAM --> CNT[count_homopolymer_lengths.py<br/>run length in every read,<br/>anchor to anchor, per strand]
    WT --> CNT
    CNT --> LC[(hp_length_counts.tsv<br/>hp_read_filter.tsv)]

    LC --> CS[cohort_stats.py<br/>site QC + background per group]
    CS --> STAB[(hp_cohort_stats.tsv<br/>hp_sample_alleles.tsv)]
    CS --> HOT[(homopolymer_hotspots.bed<br/>ranked, organisers' format)]

    LC --> SB[strand_bias_test.py<br/>Fisher: variant split vs coverage split]
    SB --> SBT[(hp_strand_bias.tsv)]

    LC --> SC[somatic_candidates.py<br/>tumor outliers + evidence]
    CS --> SC
    SBT --> SC
    QCT --> SC
    SC --> SCT[(hp_somatic_candidates.tsv<br/>hp_sample_noise.tsv)]

    STAB --> CL[classify_homopolymer_variants.py<br/>held-out background per strand<br/>+ gnomAD lookup]
    GN[gnomAD v2.1.1 GRCh37] --> CL
    CL --> CLT[(hp_variant_classification.tsv<br/>hp_population_annotations.tsv)]

    classDef out fill:#eef,stroke:#88a
    class WT,QCT,LC,STAB,HOT,SBT,SCT,CLT out
```

| Task part | Answered by |
|---|---|
| Warm-up: homopolymers ≥ 4, ranked by length | `warmup_homopolymers.tsv` |
| Main 1: how consistently each homopolymer is read, per sample and across the cohort | `hp_length_counts.tsv`, `hp_cohort_stats.tsv`, `homopolymer_hotspots.bed` |
| Main 2: noise vs germline vs somatic | `hp_variant_classification.tsv` (every allele, with gnomAD), `hp_strand_bias.tsv`, `hp_somatic_candidates.tsv` (tumor outliers with evidence) |
| Bonus: ML on sequence context | not started |

## How a variant is classified

```mermaid
flowchart TD
    V[Variant in a tumor sample<br/>e.g. AAAAAA → AAAAA in 14% of reads] --> O{Far above the same variant<br/>in the other tumors?<br/>robust z ≥ 5, ≥ 5 points, ≥ 10 reads}
    O -- no --> BG[Background:<br/>noise level normal for this spot]
    O -- yes --> H{Any hard reason?<br/>• one-sided strands<br/>• also present in blood<br/>• missing in the replicate<br/>• excluded site}
    H -- yes --> N[noise]
    H -- no --> R{In more than 3 patients?}
    R -- yes --> REC[recurrent:<br/>germline or site noise,<br/>check gnomAD]
    R -- no --> S{Any soft reason?<br/>• strands untestable<br/>• noisy sample<br/>• site / sample QC flag}
    S -- yes --> LOW[low_confidence]
    S -- no --> C[candidate somatic]
```

The strand test compares the variant's fraction on the forward strand with its fraction on the reverse strand, not
its share against 50/50: some amplicons (STK11, FGFR3) are read almost only from one strand, and a real variant there
is just as one-sided as its coverage.

## Results

**Where the panel is least stable** (tumor, median share of reads not at the reference length, usable sites):

| Gene | Position (hg19) | Run | Instability |
|---|---|---|---|
| ATM | chr11:108204734 | T×8 | 0.51 |
| PDGFRA | chr4:55144124 | G×4 | 0.42 |
| ATM | chr11:108204718 | T×8 | 0.38 |
| TP53 | chr17:7579410 | G×4 | 0.26 |
| ATM | chr11:108123616 | T×6 | 0.25 |
| STK11 | chr19:1221246 | G×4 | 0.25 |
| PTEN | chr10:89711856 | T×8 | 0.23 |
| KDR | chr4:55979652 | A×7 | 0.23 |

Full ranking: `results/homopolymer_hotspots.bed`. ERBB4 A×14 and NPM1 T×13 are unreadable (10–36% correct length) and
excluded as too long; 25 more sites are excluded at primer edges or for low depth (421 of 448 usable).

**Noise vs germline vs somatic:**
- **Noise is almost everything.** 16 homopolymers show a 1-base deletion at 13–46% in **all 38 tumors and all 29 blood
  samples**: a property of the sequence, not of any person. 11 of them are one-sided (e.g. PDGFRA G×4: 1% forward vs
  87% reverse) and the strand test flags them; 4 are balanced (ATM T×8 ×2, FBXW7 T×6, SMAD4 T×7) and only the cohort
  background catches them; 1 (STK11) is untestable because its amplicon is read almost only from one strand.
- **One noisy sample.** Tumor B340 has 59 outlier calls vs a median of 2, mostly one-sided, insertions as often as
  deletions, in short runs, and the fewest reads: a weak library, not microsatellite instability.
- **Germline:** no tumor homopolymer variant shows the 0 / 50 / 100% pattern. The classifier finds one likely germline
  allele in blood: PTEN chr10:89720811 +1 at 52% in VP_4251 (not in gnomAD). The gnomAD lookup confirms the noisiest
  allele is not a population variant (ATM T×8 −1: one filtered record, AF 0.0001).
- **Somatic:** 38 tumor outliers → **0 candidates**, 3 low-confidence (all from B340, e.g. VHL T×5 −1 at 14%), 35 noise.
  The classifier (`hp_variant_classification.tsv`) labels 3 alleles `somatic_candidate`: ALK C×6 −1, PIK3CA C×5 −1
  and MET T×4 +1, all in B340 at 10–15%. `somatic_candidates.py` marks the same three as noise, because each is also
  present in at least one blood sample and comes from the noisy sample. Both methods agree that every tumor-specific
  signal comes from B340; whether to trust any of it is the open call.
  Two outliers failed the replicate check (B355 STK11 13% vs 4.4% in B355_2). No confident somatic homopolymer
  mutation at ≥ 5% allele fraction, consistent with the low mutation burden of prostate cancer and a panel whose
  homopolymers are mostly 4–5-mers.

Generated reports: `results/strand_bias_report.md`, `results/somatic_candidates_report.md`.

## Caveats and open points
- **No ground truth.** Labels are "behaves like noise / like a real variant", backed by independent checks (replicates,
  blood, strand, cross-sample pattern). `03_classification.ipynb` has a synthetic calibration check of the
  classifier; in-silico spike-ins of known deletions at 5–30% into real reads would measure sensitivity end to end.
- **No flow signal.** FASTQ keeps only base calls, not the Ion Torrent flow values the vendor caller uses.
- **Batch effects.** Tumor (likely FFPE tissue) and blood (fresh whole blood) differ in chip and DNA source.
- **Two classifiers disagree on 3 B340 alleles** (see Results). Decide which rule the presentation uses.
- **Not done yet:** ML bonus (predict noise from run length, base, flanking bases, position in amplicon, depth).

## Layout
- `BioHackathon_ALT_2026/` — organisers' data (hg19, FASTQ, BED). Large files are not in git.
- `notebooks/01_eda.ipynb` — what is in the data and what it means for the pipeline.
- `notebooks/02_cohort.ipynb` — cohort noise, excluded data and edge cases (amplicon edges, strand bias, long runs, replicates, outliers).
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
- `scripts/strand_bias_test.py` → `results/hp_strand_bias.tsv` (sample × homopolymer × alt length: per-strand counts,
  Fisher p/q, fold, status `balanced` / `strand_biased` / `untestable`), `results/hp_strand_bias_cohort.tsv`
  (homopolymer × alt length × group), `results/strand_bias_report.md` (generated summary).
- `scripts/somatic_candidates.py` → `results/hp_somatic_candidates.tsv` (tumor alleles far above the other tumors, with
  every reason for/against a real mutation and a verdict `candidate` / `low_confidence` / `recurrent` / `noise`),
  `results/hp_sample_noise.tsv` (outlier profile per tumor), `results/somatic_candidates_report.md`.
- `scripts/classify_homopolymer_variants.py` → `results/hp_variant_classification.tsv` and `results/hp_population_annotations.tsv`.
- `notebooks/03_classification.ipynb` — classification summary, case studies, threshold sensitivity, and a comparison with a beta-binomial noise model.
- `openspec/` — change proposals and specs (OpenSpec), one per pipeline step, with design decisions and measured results.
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
python scripts/strand_bias_test.py                                   # ~45 s, no BAM access
python scripts/somatic_candidates.py                                 # ~2 s
python scripts/classify_homopolymer_variants.py                       # uses the saved gnomAD annotations
jupyter lab notebooks/01_eda.ipynb
```
Every step except alignment and classification runs an assert-based self-check before touching data; the counting,
cohort, strand and somatic steps write byte-identical outputs on re-run.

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
