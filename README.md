# ALT × KSE Omics Hackathon — homopolymer noise

**Signal or noise?** Ion Torrent miscounts runs of identical bases (`AAAAAA` → `AAAAA` / `AAAAAAA`). We find every
homopolymer in a 210-amplicon cancer panel, measure how stable each one is across samples, and assess which length variants are compatible with **sequencing noise**, **germline variation** or **somatic variation**.
Task: `alt_task.pdf`.

> **Start here: [final_results/](final_results/README.md).**
>
> It holds the results that answer the task: warm-up, cohort stability (including the BED submission file) and the noise / germline / somatic calls of every method side by side, with a guide on how to read each file. It is rebuilt with `python scripts/build_final_results.py`.
>
> `results/` holds every raw output and the exploratory analyses.

[One-minute presentation](docs/branch-explainer.html#tell) · [Interactive findings](docs/branch-explainer.html) · [Glossary](docs/glossary.html) (Ukrainian). Download the HTML files and open them in a browser.

[Research roadmap and next decisions (Українською)](docs/roadmap.md) · [Research sources](docs/research-sources.md)

[External Ion PGM panel evaluation (PRJEB20222)](results/prjeb20222/report.md) · [Reproduction steps](results/prjeb20222/reproduce.md)

[Six noisy G4 sites and their read orientations](results/mechanisms/report.md) · [Paired minimap2 and BWA-MEM analysis](results/realign/report.md) · [Torrent Suite motif comparison](results/mechanisms/vendor.md) · [HG001 run audit](results/unrelated/report.md)

## The question, on one homopolymer

```
Reference:   …C AAAAAA G…            1,000 reads in one sample
             AAAAAA   (6, reference)  900 reads
             AAAAA    (5, −1)          80 reads   ← variant: where does it come from?
             AAAAAAA  (7, +1)          20 reads   ← variant
```

| Origin | What it looks like across samples |
|---|---|
| Sequencing noise | recurrent fractions across samples, sometimes with strong strand dependence |
| Germline (inherited) | **~0%, ~50% or ~100%** depending on the person, with support on both strands |
| Somatic (tumor) | support on both strands in a tumor, with orthogonal confirmation and adequate coverage of a verified matched normal |

## Data

| | Samples | Reads / sample (median) | Depth / amplicon (median) | Who |
|---|---|---|---|---|
| Tumor | 38 (B351 and B355 comparisons have unresolved sample identity) | 515 k | 2,077 | prostate cancer, men |
| Blood | 29 | 162 k | 667 | whole blood, unrelated women without blood cancer |

Panel: 210 amplicons (~117 bp) in 50 cancer genes, hg19, chr1–22 only. Dataset documentation in
[the EDA notebook](notebooks/01_eda.ipynb) describes separate chips for tumor and blood (`368OW` and `P897M`),
with the same primers (read ends identical in ≥96% of amplicons). Noise profiles differ between the cohorts.
Chip, specimen type and coverage co-vary, so the analysis uses separate backgrounds and leaves the cause
of the difference open. The unrelated blood cohort provides a cross-sample comparison. Origin assessment
would require verified normal material from the tumor donor.

## Progress

| Line of evidence | Sequencing noise | Germline variant | Somatic variant | Implemented |
|---|---|---|---|:---:|
| **Variant allele fraction (VAF)** | Variable; can be high | Typically ~50% or ~100% | Variable, often intermediate or low | ✅ |
| **Cohort background** | Similar VAF across many samples | Distinct genotype clusters | Elevated VAF in one or several tumors | ✅ |
| **Strand bias** | Frequently present | Usually balanced | Usually balanced | ✅ |
| **Read-based phasing** | Often occurs on both haplotypes | Associated with one haplotype if heterozygous | Typically associated with one haplotype | ✅ |
| **Unrelated healthy samples** | Frequently observed | May occur depending on population frequency | Generally absent above technical background | ✅ |
| **gnomAD frequency** | Usually absent | Potentially present | Usually absent or rare | ✅ |
| **Cancer mutation databases** | Occasionally reported as artefacts | May be reported | Potentially recurrent in the same cancer type | ✅ |
| **Technical replicate concordance** | Variable; systematic errors can reproduce | High | High, given sufficient coverage | ✅ |
| **Homopolymer instability** | More likely at unstable loci | Not inherently associated | Not inherently associated | ✅ |
| **Allele-specific read quality** | Potentially lower | Generally high | Generally high | ◐ |
| **Position within read or amplicon** | May concentrate near boundaries | No expected positional bias | No expected positional bias | ◐ |
| **Sample-wide noise level** | More frequent in noisy samples | Not directly associated | Not directly associated | ✅ |
| **DeepVariant (CNN)** | Low variant confidence | High alternative genotype probability | May miss low-VAF variants | ☐ |
| **DeepSomatic (CNN)** | Low somatic confidence | Predicted non-somatic | High somatic confidence | ☐ |
| **NeuSomatic (CNN)** | Low somatic confidence | Predicted non-somatic | High somatic confidence | ☐ |
| **ClairS-TO (deep learning)** | Low somatic confidence | Predicted non-somatic | High somatic confidence in tumor-only data | ☐ |
| **Strelka2 (statistical model + Random Forest)** | Low variant confidence | High germline confidence | High somatic confidence | ☐ |
| **Torrent Variant Caller (Ion Torrent-specific)** | Low variant confidence | Supported in germline mode | Supported in somatic mode | ☐ |
| **Variant caller concordance** | Potential disagreement or shared systematic errors | Greater agreement expected | Greater agreement expected | ☐ |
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
    CS --> HOT[(homopolymer_hotspots_strict.bed<br/>organisers' 6-column format<br/>+ homopolymer_hotspots.bed with stats)]

    LC --> SB[strand_bias_test.py<br/>Fisher: variant split vs coverage split]
    SB --> SBT[(hp_strand_bias.tsv)]

    CB[cBioPortal: ~4,900 prostate cancers<br/>Illumina, hg19] --> FC[fetch_prostate_catalog.py<br/>indels at panel homopolymers]
    FC --> FCT[(prostate_catalog_hits.tsv)]
    LC --> SC[two_cohort_rules.py<br/>step 1: outliers inside each cohort<br/>step 2: tumor vs blood vs prostate catalogue]
    CS --> SC
    SBT --> SC
    QCT --> SC
    FCT --> SC
    SC --> SCT[(hp_cohort_outliers.tsv<br/>hp_cohort_comparison.tsv<br/>hp_sample_noise.tsv)]

    STAB --> CL[classify_homopolymer_variants.py<br/>held-out background per strand<br/>+ gnomAD lookup]
    GN[gnomAD v2.1.1 GRCh37] --> CL
    CL --> CLT[(hp_variant_classification.tsv<br/>hp_population_annotations.tsv)]

    BAM --> PH[phase_homopolymers.py<br/>het SNPs via bcftools,<br/>reads split by SNP allele,<br/>Fisher + strand-stratified CMH]
    WT --> PH
    PH --> PHT[(hp_het_snps.tsv<br/>hp_haplotype_counts.tsv<br/>hp_haplotype_evidence.tsv)]

    classDef out fill:#eef,stroke:#88a
    class WT,QCT,LC,STAB,HOT,SBT,SCT,CLT,FCT out
```

| Task part | Answered by |
|---|---|
| Warm-up: homopolymers ≥ 4, ranked by length | `warmup_homopolymers.tsv` |
| Main 1: how consistently each homopolymer is read, per sample and across the cohort | `hp_length_counts.tsv`, `hp_cohort_stats.tsv`, `homopolymer_hotspots_strict.bed` (submission format), `homopolymer_hotspots.bed` (same ranking + stats) |
| Main 2: noise vs germline vs somatic | `hp_variant_classification.tsv` (every allele, with gnomAD), `hp_strand_bias.tsv`, `hp_cohort_outliers.tsv` (outliers inside each cohort), `hp_cohort_comparison.tsv` (cancer or machine, per allele) |
| Bonus: ML on sequence context | [Held-out predictions and interpretation](notebooks/04_ml_noise_prediction.ipynb) |

## How the two-cohort rules work

Tumor (38 men with prostate cancer, run 368OW) and blood (29 unrelated women without blood cancer, run P897M) differ
in people, tissue and sequencing run, and blood has ~2× the homopolymer error. They are never pooled: each sample is
judged only against its own cohort, and the cohorts are compared only at the level of a whole allele.

**Step 1, inside one cohort (one sample, one allele):**

```mermaid
flowchart TD
    V[Allele in one sample<br/>e.g. AAAAAA → AAAAA in 14% of reads] --> O{Far above the same allele<br/>in the other samples of the SAME cohort?<br/>robust z ≥ 5, ≥ 5 points, ≥ 10 reads}
    O -- no --> BG[background noise]
    O -- yes --> H{Technical veto?<br/>• one-sided strands<br/>• missing in the replicate<br/>• excluded site}
    H -- yes --> N[noise]
    H -- no --> R{Outlier in more than<br/>3 patients of the cohort?}
    R -- yes --> REC[recurrent → step 2]
    R -- no --> F{Fraction on both strands<br/>35–65% or ≥ 85%?}
    F -- yes --> G[tumor: germline_or_clonal<br/>blood: germline_like]
    F -- no --> S[tumor: somatic_candidate<br/>blood: blood_low_vaf]
```

Confidence is `low` when the strands are untestable, the sample is noisy in its own cohort, or a site or sample QC flag
is set.

**Step 2, between cohorts (one allele, all samples).** A covered sample contributes zero when
the allele is absent. Missing eligible coverage in either cohort leaves the comparison unresolved.
The catalogue test uses a binomial tail at the highest observed study rate with a floor of 1/2069.
The studies overlap and coverage varies. This heuristic cannot establish the origin of a variant.

```mermaid
flowchart TD
    A[Allele] --> C{Both cohorts covered?}
    C -- no --> IC[insufficient_coverage]
    C -- yes --> SYS{Median ≥ 1%<br/>in either cohort?}
    SYS -- no --> BG[background]
    SYS -- yes --> BOTH{Blood median ≥ 0.5%<br/>and tumor median ≥ 0.5%?}
    BOTH -- yes --> MS[machine_shared]
    BOTH -- "tumor only" --> P{Too many tumor carriers<br/>for a prostate cancer mutation?<br/>p < 1e-6}
    P -- yes --> MT[machine_tumor_run]
    P -- no --> PC[possible_cancer]
    BOTH -- "blood only" --> MB[machine_blood_run]
```

The strand test compares the variant's fraction on the forward strand with its fraction on the reverse strand, not
its share against 50/50: some amplicons (STK11, FGFR3) are read almost only from one strand, and a real variant there
is just as one-sided as its coverage.

## Results

### In plain words

1. **Shared background.** 494 alleles show elevated fractions in both cohorts, including ATM T×8,
   PDGFRA G×4 and TP53 G×4. Run, tissue and donor differences are confounded.
2. **Coverage matters.** APC A×4 −1 and KRAS T×4 −1 meet the tumor-run heuristic. Seven alleles
   lack eligible coverage in one cohort, including RB1 T×5 ±1 at chr13:48953707.
3. **Eight low-confidence tumor candidates** occur in one noisy sample. Three agree with the
   primary classifier. Both methods use the same underlying reads.
4. **One germline-like PTEN insertion** in VP_4251 has 271/522 reads and similar support on both
   strands. Its origin remains unconfirmed.
5. **Threshold sensitivity.** Changing the excess threshold from 4 to 8 percentage points yields
   10 to 3 candidates. See the [validation report](results/cohort_validation.md).
6. **Sample-level instability.** The [MSI-like screen](results/msi_report.md) flags B340 and
   VP_3434, both with barcode IonXpress_018 in different runs. Across 27 shared barcodes the
   reported Spearman correlation is 0.42. This motivates technical review. The data cannot
   establish a barcode effect or diagnose repair deficiency.
7. **Needlestack comparison.** With `-B -Q 0`, Needlestack recovers the PTEN signal and four
   balanced B340 alleles. Of 58 calls, 27 involve barcode 018 and 45 show strand bias in our
   test. See the [comparison](results/needlestack_report.md) for parameter sensitivity.
8. **Public cohort context.** Of 3,591 deduplicated prostate cancers, 92 carry a panel
   homopolymer mutation and six carry multiple such mutations. All six are hypermutated.
   The [catalog analysis](results/catalog_cooccurrence_report.md) provides context for B340.
   This panel cannot establish its repair status.
9. **Measured detection limit.** The 16 known prostate homopolymer mutations were planted into our real
   reads, one sample at a time, and judged by the unchanged step-1 rules. They are found in 29% of tumors at 5%
   of reads, 86% at 7.5%, 94% at 10% and all from 15%, in line with the calculated limits. See the
   [spike-in report](results/spike_in_report.md).
10. **Machine error pattern.** Errors rise with run length and are mostly deletions: 63% of misread reads in
    the tumor run, 60% in the blood run, 71–81% in A/T runs of 6–8. "Mostly deletions" therefore cannot indicate
    repair deficiency here. See the [error pattern report](results/error_pattern_report.md).
11. **Pooled MSI screen.** Extra deletions beyond the cohort at the same sites, pooled over the long A/T runs
    and per strand, flag no sample. B340's extra deletions are on one strand. Synthetic MSI is found in 74% of
    tumors at 5% of reads losing a base and all at 8%. See the [pooled MSI report](results/pooled_msi_report.md).
12. **ClinVar.** The VP_4251 PTEN insertion is ClinVar c.968dup (156511), Pathogenic/Likely pathogenic for
    PTEN-related disorders, multiple submitters, no conflicts. 8 of 16 non-noise calls match a ClinVar record,
    including barcode-018 artifacts, so a match alone does not support a call (`results/clinvar_hits.tsv`).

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

[The cohort notebook](notebooks/02_cohort.ipynb) reconciles 448 intervals in the warm-up and QC inventory
with 444 distinct BED intervals. The BED can have several observed lengths per interval and includes some
QC-excluded sites. The QC has 421 usable intervals and 27 excluded intervals, with overlapping exclusion
reasons. IDH1, FGFR3, NPM1 and SMO are absent from the BED at the specific intervals listed in the notebook
because zero tumor and zero blood samples reached 100 counted reads. For NPM1 T×13 instability is
unavailable. The compared ATM T×8 interval has measurable instability and a strand-dependent error rate.

**Noise and origin assessment**

- **Recurrent noise patterns.** Sixteen intervals show one-base deletions across both cohorts, including
  strongly strand-dependent PDGFRA and TP53 signals. Recurrent ATM T×8 deletions have a high cohort
  background. A filtered gnomAD record gives no reliable frequency for the exact ATM allele.
- **Blood PTEN.** The VP_4251 insertion has 52% pooled support with similar fractions on both strands,
  consistent with the `likely_germline` label. Independent confirmation and another tissue from the
  donor would help establish origin. An absent exact gnomAD record leaves its frequency unknown.
- **Tumor B340.** This sample has 61 lax outlier calls in the separate QC summary, compared with a tumor
  median of 2. The saved classifier identifies ALK C×6 −1, PIK3CA C×5 −1 and MET T×4 +1 as
  `somatic_candidate` with pooled support of 10–15%. The two-cohort rules agree: all 8 tumor
  `somatic_candidate` calls (ALK, VHL, 2× PIK3CA, 2× FGFR3, MET, RB1; 7–16%) are in B340, all with
  `low` confidence because B340 is the noisy sample of the tumor cohort. The blood cohort has its own
  noisy sample, VP_3434 (49 lax outliers, cohort median 7).
  VP_3434 ranks 1st, 3rd and 1st in adequately covered blood for the three exact alleles. The shared index
  `018` and the ranks are descriptive. Sample identity, contamination and a shared run require
  independent evidence. NOTCH1 in B340 remains `uncertain` given strand disagreement and the distinct
  evidence assessments. PIK3CA passes a 5-point margin and becomes uncertain at 6 points.
- **Catalogue context.** APC A×6 +1 (T1556Nfs*3) occurs in 34 distinct catalogue patients.
  B340 shows 10.6% pooled support with a strong strand imbalance, triggering the noise veto.
  The VP_4251 PTEN insertion (N323Kfs*2) occurs in six distinct catalogue patients.
  Catalogue matches alone cannot determine the origin of an individual observation.
- **Sample relationships.** B351 and B355 have similar profiles within each named comparison.
  The secondary tumor screen also uses name-based grouping for its replicate checks. These are descriptive
  comparisons with unresolved identity. Technical reproducibility requires verified same-material repeats.

[The classification notebook](notebooks/03_classification.ipynb) shows strand support, eligible blood
ranks, margin-by-margin decisions and the evidence needed to resolve each candidate. These cases describe
what the reads support. Clinical interpretation would require verified matched normals and independent
confirmation. gnomAD lookups distinguish records that are filtered, missing, unavailable or outside the
lookup shortlist. Those categories supply no reliable frequency. The synthetic check calibrates an
individual strand model on known counts. The cohort comparison reports agreement between methods.

Run `python scripts/validate_cohorts.py` after `python scripts/two_cohort_rules.py` to refresh the threshold, agreement and null tables.

Generated reports are in `results/strand_bias_report.md`, `results/two_cohort_report.md`, `results/depth_bootstrap_report.md`,
`results/msi_report.md`, `results/needlestack_report.md`, `results/catalog_cooccurrence_report.md`,
`results/spike_in_report.md`, `results/error_pattern_report.md` and `results/pooled_msi_report.md`.

## Related methods

Our rules follow published designs for deep targeted sequencing without matched normals:

| Method | Idea we share | Why we did not just run it |
|---|---|---|
| shearwater / deepSNV ([Gerstung 2014](https://academic.oup.com/bioinformatics/article/30/9/1198/234115)) | Error profile per position from many unmatched samples (beta-binomial), samples with high VAF left out of the background | Built for SNVs |
| AmpliSolve ([Kleftogiannis 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6679440)) | Ion AmpliSeq: noise estimated per position **and per strand** from normal samples | SNVs only |
| Needlestack ([Delhomme 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7182099)) | Robust regression of error counts across the cohort; a sample far above the fit is a variant Indels supported: run as an independent check (`needlestack_report.md`) |
| MSIsensor-pro ([Jia 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7393535)) | Run-length distribution per microsatellite vs baseline; score = share of unstable sites | Needs long microsatellites; we reuse the idea in `msi_score.py` |
| Yeo et al. ([2012](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3446914/)) | Ion homopolymer indel errors are removed by allele-fraction filters and grow with depth | Matches our depth bootstrap: more reads do not remove them |

Not applicable here: Torrent Variant Caller (needs the flow signal, absent from FASTQ), PureCN (needs copy number and many germline SNPs; our panel is too small), ClairS-TO (long reads), DeepVariant (no Ion Torrent model), RareVar (SNVs, needs a pooled benchmark sample).

## Layout
- `BioHackathon_ALT_2026/` — organisers' data (hg19, FASTQ, BED). Large files are not in git.
- `notebooks/01_eda.ipynb` — what is in the data and what it means for the pipeline.
- `notebooks/02_cohort.ipynb` — cohort noise, coverage and exclusions, strand bias, long runs and sample comparisons.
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
  `results/homopolymer_hotspots_strict.bed` (**submission file**: exactly the 6 columns of `Homopolymer_Hotspots_Example.bed`,
  one line per non-reference length allele, ranked by tumor instability, excluded sites last),
  `results/homopolymer_hotspots.bed` (same ranking, plus the reference-length line and 11 cohort-statistics columns,
  with a `#` header). Tumor and blood are separate backgrounds.
- `scripts/strand_bias_test.py` → `results/hp_strand_bias.tsv` (sample × homopolymer × alt length: per-strand counts,
  Fisher p/q, fold, status `balanced` / `strand_biased` / `untestable`), `results/hp_strand_bias_cohort.tsv`
  (homopolymer × alt length × group), `results/strand_bias_report.md` (generated summary).
- `scripts/fetch_prostate_catalog.py` → `results/prostate_catalog_hits.tsv`, `results/prostate_catalog_studies.tsv`
  (indels at panel homopolymers in 6 public prostate cancer studies from cBioPortal; the only online step, output committed).
- `scripts/two_cohort_rules.py` → `results/hp_cohort_outliers.tsv` (sample × allele outliers inside each cohort, with
  label, confidence, reasons, prostate catalogue and gnomAD support), `results/hp_cohort_comparison.tsv` (allele ×
  both cohorts: medians, carriers, detection limit, catalogue rate, verdict), `results/hp_sample_noise.tsv` (outlier
  profile per sample, per cohort), `results/two_cohort_report.md`.
- `scripts/run_needlestack.sh` → `results/needlestack/{tumor,blood}.vcf.gz` (Needlestack v2.0.0 per cohort on the
  homopolymers, Docker, `-B -Q 0`); `scripts/needlestack_compare.py` → `results/needlestack_comparison.tsv`,
  `results/needlestack_report.md` (each call matched to our fraction, z, strand test and label).
- `scripts/msi_score.py` → `results/msi_scores.tsv`, `results/msi_report.md` (MSI-like score per sample within its
  cohort, deletion and strand pattern, barcode effect across the two runs; a flagged sample is labelled technical
  first by the barcode partner in the other run and by the blood negative control).
- `scripts/catalog_cooccurrence.py` → `results/prostate_catalog_samples.tsv` (fetched once: tumor mutation burden, MSI
  score, truncating MLH1/MSH2/MSH6/PMS2 per public sample), `results/catalog_cooccurrence.tsv` (one row per person),
  `results/catalog_cooccurrence_report.md` (shuffle test and repair signs).
- `scripts/spike_in.py` → `results/spike_in.tsv`, `results/spike_in_summary.tsv`, `results/spike_in.png`,
  `results/spike_in_report.md` (known prostate homopolymer mutations planted into real reads at 1–50%, judged by the
  unchanged step-1 rules: from which level are they found?).
- `scripts/error_pattern.py` → `results/error_pattern.tsv`, `results/error_pattern.png`, `results/error_pattern_report.md`
  (deletions vs insertions by run length, base and run).
- `scripts/pooled_msi.py` → `results/pooled_msi.tsv`, `results/pooled_msi_power.tsv`, `results/pooled_msi.png`,
  `results/pooled_msi_report.md` (extra deletions beyond the machine pooled over long A/T runs, per strand; power
  from synthetic MSI).
- `scripts/fetch_clinvar.py` → `results/clinvar_hits.tsv` (ClinVar records that are exactly our non-noise alleles;
  online once, sends positions only).
- `scripts/depth_bootstrap.py` → `results/depth_bootstrap.tsv`, `results/depth_bootstrap_report.md` (thinning tumors
  to blood depth keeps the 2× error gap: the gap is the run, not the depth).
- `scripts/classify_homopolymer_variants.py` → `results/hp_variant_classification.tsv` and `results/hp_population_annotations.tsv`.
- `scripts/phase_homopolymers.py` → `results/hp_het_snps.tsv` (every heterozygous SNP call per sample, `selected` / `rejected`
  with reasons), `results/hp_haplotype_counts.tsv` (sample × homopolymer × SNP × haplotype × strand × observed length → reads),
  `results/hp_haplotype_evidence.tsv` (sample × homopolymer × SNP × alt length: per-haplotype alt fractions, Fisher and
  strand-stratified CMH p/q, odds ratio, status `haplotype_specific` / `haplotype_one_strand` / `not_associated` / `untestable`).
  SNP calls are cached in `work/phasing/snps.vcf.gz`. Add `--gnomad-index work/gnomad.genomes.r2.1.1.sites.vcf.bgz.tbi`
  (index download: see Variant classification) to record the gnomAD status and AF of each selected SNP (~3 min, network).
- `notebooks/03_classification.ipynb` — classification summary, case studies, threshold sensitivity, and a comparison with a beta-binomial noise model.
- `openspec/` — change proposals and specs (OpenSpec), one per pipeline step, with design decisions and measured results.
- `work/` — local intermediate files (minimap2 index, BAMs). Not in git.

## Predicting instability before sequencing

[Notebook 04](notebooks/04_ml_noise_prediction.ipynb) asks whether local sequence context
helps prioritize unstable loci on unseen amplicons. The target is the median fraction of
retained tumor reads with a non-reference length at each usable site. This is a design-time
estimate of instability. It cannot establish the origin of an individual variant.

We keep the original five ALT folds (421 loci, 190 amplicons). Each outer training set
uses three inner folds grouped by amplicon for selection by pooled MAE. Ridge, Random Forest
and Gradient Boosting predict either the fraction directly or a correction to the
training-only median by run length. The baseline can win. The final refit uses all ALT
training loci and contributes no test predictions.

The length median won all five selections (MAE 1.631 percentage points, Recall@20 0.50).
On the 287 shared loci, forcing a learned sequence-only strategy increased ALT MAE from
1.668 to 1.924 points but reduced HG002 MAE from 7.501 to 6.835. Four folds chose a forest
using length alone. The external difference cannot be attributed to flanking sequence alone.

The [metrics](results/ml/metrics.tsv) include errors in percentage points, Spearman rank
correlation and expected Recall@20 with fractional credit for boundary ties. Confidence
intervals resample whole amplicons in pairs on fixed predictions. The
[feature comparison](results/ml/ablations.tsv) and [permutation results](results/ml/importances.tsv)
use Ridge on the same held-out groups. HG002 was seen during the earlier pilot, so the
[shared-site comparison](results/ml/transfer.tsv) is retrospective. Only sequence-based
predictions are transferred. HG005 remains unused.

### Short-run outliers

Run `python scripts/unexpected_instability.py` with scikit-learn ≥1.6 for the
[exploratory ranking experiment](results/unexpected/report.md). It evaluates six unusually
unstable four-base runs at a fixed review budget and repeats grouped splits for two strategies.
This experiment leaves the main scorer and GIAB results unchanged.

### Train and score locally

Use Python 3.12 and the dependencies from environment.yml. Update an existing environment
with `mamba env update -n alt-hp -f environment.yml`. Training uses the saved warm-up TSV
and the original GIAB fold assignment. Run from the repository root.

```bash
conda activate alt-hp
python scripts/homopolymer_ml.py train
python scripts/homopolymer_ml.py transfer
python scripts/homopolymer_ml.py score results/warmup_homopolymers.tsv work/ml/example.tsv
python scripts/homopolymer_ml.py score results/warmup_homopolymers.tsv work/ml/example_learned.tsv --model-dir work/ml/learned
python -m unittest discover -s scripts -p 'test_*.py'
```

Training writes aggregate results under `results/ml/` and a local model under `work/ml/`.
The default scorer uses the winning length median. The second scoring command uses the
best learned alternative from the full ALT inner selection (residual Ridge, length only,
alpha 10). Both examples illustrate inference on known designs. Use the
[held-out predictions](results/ml/predictions.tsv) for performance estimates.
Transfer checks the frozen hashes before reading HG002 observations. For a new panel, replace
the example input with a tab-separated design table. Use hg19 coordinates, zero-based start
and exclusive end. Required fields are `chrom`, `start`, `end`, `amplicon`, `length`, `base`,
`left_flank`, `right_flank`, `dist_to_edge` and `crosses_edge`. Each flank has ten uppercase
reference bases in genomic order. Negative edge distance means the run crosses a boundary
and requires `crosses_edge=True`. Crossings and lengths outside 4–8 retain a status and
an empty prediction. Treat eight-base predictions cautiously given only two training amplicons.
Scores are fractions in [0, 1]. Use only trusted local joblib artifacts with matching
library versions from [the run manifest](results/ml/run.json).

## External check with GIAB

The [Ukrainian report](results/giab/report.md) compares one HG002 Ion Proton run
([SRR1767406](https://www.ebi.ac.uk/ena/browser/view/SRR1767406)) with ALT at shared loci.
The length baseline uses five amplicon-disjoint folds. The same 287 loci give 1.67 percentage
points of mean absolute error against ALT tumor medians and 7.50 against HG002.
This single-run comparison cannot establish the cause of the shift or somatic calling accuracy.

From the repository root with the project environment activated, reproduce the report offline
using the checked-in aggregates and run the isolated tests.

```bash
python scripts/giab_eval.py report
python -m unittest discover -s scripts -p test_giab.py
```

The [run manifest](results/giab/run.json) records sources, hashes, network bytes, cache size
at startup and elapsed seconds. The [inventory](results/giab/intervals.tsv) uses zero-based,
half-open coordinates. Empty measurements are unavailable. The [metrics](results/giab/metrics.tsv)
separate measured cohort agreement from held-out predictions.

To repeat the optional online pilot, provide the local hg19 FASTA and index from Setup, then run
`python scripts/giab_pilot.py` followed by `python scripts/giab_eval.py report`. This rewrites
the pilot summaries in results/giab. Only the public benchmark, indexes and selected BAM ranges
are requested. Reuse work/giab to resume. Each invocation allows 2 GiB of response bodies and
30 minutes, with a ten-amplicon probe first. A partial run withholds panel metrics. The original
pilot used about 196 MB of cached inputs and 168 MB of new ranges. Run the report command
after interruption to refresh the status.

### Frozen prediction contract

The original pilot used [folds.tsv](results/giab/folds.tsv) with the length baseline alone.
The ML workflow above reads this split without altering the pilot. The following optional
interface applies only to a new GIAB pilot.
For a fresh experiment in a separate workspace before collecting external observations,
run `python scripts/giab_eval.py freeze` with no prior GIAB outputs. Use the resulting fold
assignments to train only on the other four folds of ALT tumor data, with sequence features
available before sequencing. Optionally rerun `freeze --predictions path/to/predictions.tsv`
before the pilot. Required tab-separated columns are `chrom start end amplicon fold model
features train_amplicons prediction`. Supply one row per usable ALT interval, one model name,
`sequence_only` for features, comma-separated sorted training amplicon IDs for each fold and
a fraction in [0,1]. The validator checks declared splits. Actual training requires independent
provenance review. Keep HG002 out of fitting and tuning. The paired bootstrap resamples whole
amplicons and estimates model minus baseline MAE on fixed predictions.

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
python scripts/fetch_prostate_catalog.py                             # online, ~1 min; output is committed
python scripts/two_cohort_rules.py                                   # ~3 s, offline
python scripts/msi_score.py                                          # ~3 s
python scripts/catalog_cooccurrence.py                               # online once (~20 s), then ~6 s offline
python scripts/fetch_clinvar.py                                      # online, ~1 min; output is committed
python scripts/spike_in.py                                           # ~10 s
python scripts/error_pattern.py                                      # seconds
python scripts/pooled_msi.py                                         # ~10 s, after msi_score.py
bash scripts/run_needlestack.sh                                      # Docker, ~1 h on 10 cores; VCFs are committed
python scripts/needlestack_compare.py                                # seconds
python scripts/classify_homopolymer_variants.py                       # uses the saved gnomAD annotations
python scripts/phase_homopolymers.py                                 # bcftools SNP calls (cached) + read phasing
jupyter lab notebooks/01_eda.ipynb
```
Every step except alignment and classification runs an assert-based self-check before touching data; the counting,
cohort, strand, two-cohort and bootstrap steps write byte-identical outputs on re-run.

## Reproduce the reports offline

From the repository root, use the existing `alt-hp` environment and checked-in `results/` tables.
All three reports start in fresh kernels and read local inputs. They require no FASTQ, BAM or population
downloads.

```bash
conda activate alt-hp
jupyter nbconvert --to notebook --execute --inplace notebooks/02_cohort.ipynb
jupyter nbconvert --to notebook --execute --inplace notebooks/03_classification.ipynb
jupyter nbconvert --to notebook --execute --inplace notebooks/04_ml_noise_prediction.ipynb
```

The QC inventory counts genomic intervals by `chrom, start, end` (0-based hg19, end-exclusive).
The classification and sensitivity reports count full-sample-ID × interval × observed non-reference
length observations. The blood comparison expands these exact alleles to each covered blood sample
using the read-filter depths and the length counts, including covered zeros. It ranks pooled fractions
at depth ≥100, with tied ranks and a flag for either strand below 25 counted reads. Fractions use
retained reads and are unavailable on strands with zero depth.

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

The classification TSV has one row per full sample ID, interval and observed non-reference length. The `dp_*`, `alt_*` and `af_*`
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

## Ion Torrent error motifs and technical repeats

Read the [Ukrainian analysis](results/motifs/report.md). Use the same Python environment and frozen
inputs as the short10 experiment, with pysam, the local indexed hg19 FASTA and the original GIAB pilot.
Run from the repository root. The two [Torrent Suite tables](https://github.com/iontorrent/TS/tree/master/plugin/variantCaller/share/TVC/sse)
stay local. The analysis verifies their SHA-256 hashes before scoring.

```sh
mkdir -p work/ml-review/sse
for table in ampliseqexome_germline_p1_hiq_motifset.txt motifset.txt; do
  curl -fL "https://raw.githubusercontent.com/iontorrent/TS/master/plugin/variantCaller/share/TVC/sse/$table" -o "work/ml-review/sse/$table"
done
python scripts/hg002_repeats.py --fetch
python scripts/ion_motifs.py
python -m unittest discover -s scripts -p 'test_*.py'
```

The first command with --fetch reads about 473 MB of BAM ranges plus any missing indexes from
[GIAB](https://github.com/genome-in-a-bottle/giab_data_indexes/blob/master/AshkenazimTrio/alignment.index.AJtrio_IonTorrent_exome_TMAP_GRCh37_07292015).
Omit --fetch to replay from work/ml-review/offpanel. With published runs.tsv and ranges.json,
only the offline ion_motifs.py step is needed to regenerate analytical tables. The Markdown report
is a reviewed interpretation of these outputs.

The frozen input results/motifs/cohort.tsv contains SRR1767406 counts for maximal length-four
runs at least 1 kb outside the panel in accessible pilot windows. The window column identifies
a cached region group. Selection used hg19, GIAB v4.2.1 confident reference calls with three
flanking bases per side, and the original pilot coverage checks. All later runs retain the same
coordinates. Index MD5 and per-range SHA-256 values are recorded in ranges.json.

Matching uses the first field of each table row, anchors the full run length and base, and
matches a left suffix and right prefix with single-base dot wildcards. Reverse matches use the
reverse complement of the entire context. Identical patterns count once per orientation. This
approach borrows the context encoding from [Torrent Suite ErrorMotifs](https://github.com/iontorrent/TS/blob/master/Analysis/VariantCaller/Splice/ErrorMotifs.cpp).
It skips vendor probability calculations and variant filtering. Match counts have no probability units.

## Predicting recurrence across HG002 runs

The [Ukrainian report](results/recurrence/report.md) compares fixed reference-based rankings on
19 held-out chromosomes and then on ALT. Run offline from the repository root with the project
environment. For an older environment run `mamba env update -n alt-hp -f environment.yml`
first. The checked-in results/motifs tables suffice. No BAM, FASTA or downloads are needed.

```sh
python scripts/recurrence.py train
python scripts/recurrence.py transfer
python -m unittest discover -s scripts -p 'test_*.py'
```

Training regenerates the HG002 tables and freeze.json in results/recurrence. Transfer checks the
input and code hashes, versions, HG002 outputs and deterministic model refit before scoring ALT.
Run both steps in the same environment. Verifying the published freeze directly requires the exact
versions listed in [freeze.json](results/recurrence/freeze.json). Platform-dependent numerical
differences can also change the fitted model hash. The reviewed report describes the published run.
The two endpoints differ. HG002 measures recurrent instability across technical runs and ALT
uses median tumor instability. Compare ranks and review yield across these experiments.

## Does the HG002 ranking transfer to HG003?

[Ukrainian report](results/hg003/report.md) · [Paired outcomes](results/hg003/paired.tsv) ·
[Regional differences](results/hg003/regions.tsv) · [Prespecified decision](results/hg003/decision.tsv)

From the project environment, reproduce the numerical analysis from checked-in counts with
`python scripts/hg003.py report`. This offline command verifies the HG002 freeze, checks coverage
and instability against the counts, and regenerates HG003 tables. The interpretation is reviewed
separately. Run `python -m unittest discover -s scripts -p 'test_hg003*.py'` for targeted tests.

To reconstruct counts, use the local indexed hg19 FASTA and `python scripts/hg003.py fetch`.
This requests about 760 MB from NCBI, including indexed ranges of the four
[GIAB runs](https://github.com/genome-in-a-bottle/giab_data_indexes/blob/master/AshkenazimTrio/alignment.index.AJtrio_IonTorrent_exome_TMAP_GRCh37_07292015)
and the HG003 GRCh37 v4.2.1 benchmark. Reuse work/hg003 to resume a transfer or run
`python scripts/hg003.py replay` to recount from a full local cache with network access disabled.
The source manifest records checksums for the downloaded ranges. An interrupted acquisition
records insufficient evidence under work/hg003 and leaves any published results in place.
