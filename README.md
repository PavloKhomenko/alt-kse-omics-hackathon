# ALT × KSE Omics Hackathon — homopolymer noise

**Signal or noise?** Ion Torrent miscounts runs of identical bases (`AAAAAA` → `AAAAA` / `AAAAAAA`). We find every
homopolymer in a 210-amplicon cancer panel, measure how stable each one is across samples, and assess which length variants are compatible with **sequencing noise**, **germline variation** or **somatic variation**.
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
| Bonus: ML on sequence context | not started |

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

**Step 2, between cohorts (one allele, all samples).** All tumors are the same cancer type, so an allele present in
most tumors could in principle be a recurrent prostate cancer mutation. It is called machine error when it is also in
blood (other people, no prostate cancer, other run), or when far more of our tumors carry it than any study of ~4,900
public prostate cancers sequenced on Illumina would allow (binomial test at the highest rate seen in any one study).

```mermaid
flowchart TD
    A[Allele, cohort medians] --> SYS{Median ≥ 1%<br/>in either cohort?}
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

1. **Almost every homopolymer length difference is the machine.** The same spots carry the same errors at
   similar levels in tumors and in blood. Blood comes from women without prostate cancer, sequenced on another
   run, so an error seen in both cannot be prostate cancer: 494 alleles (`machine_shared`), led by ATM T×8,
   PDGFRA G×4 and TP53 G×4. Blood has ~2× the error of tumors at almost every spot. That comes from the run,
   not from its lower read depth: cutting tumors down to blood depth keeps their error at 2% vs 3.8%
   (`depth_bootstrap_report.md`).
2. **Four errors appear only in tumors, and they are still the machine.** RB1 T×5 ±1, APC A×4 −1 and KRAS
   T×4 −1 are in 19–28 of our 38 tumors. In ~4,900 public prostate cancers sequenced on Illumina, none of these
   changes appears. A real cancer mutation cannot be that common in our tumors and absent from 4,900 others
   (p < 1e-50).
3. **No convincing cancer mutation.** All 8 tumor alleles above the other tumors are in one sample, B340, which
   is noisy everywhere (59 odd spots vs 2 in a typical tumor), so all 8 are low confidence. The blood cohort has
   its own noisy sample, VP_3434. **Both carry the same barcode, IonXpress_018, in two different runs**, and across
   the 27 barcodes used in both runs the noise level of the tumor and the blood sample goes together (Spearman 0.42,
   p = 0.03). An MSI-like score (MSIsensor-pro idea) flags B340 (13% unstable sites) and VP_3434 (10%). Blood of a
   woman without blood cancer cannot be microsatellite-unstable, and the same barcode is flagged in both runs, so
   B340's noise is technical and follows the barcode (`msi_report.md`). "Mostly deletions" cannot show broken repair
   here, because the machine itself misreads mostly as deletions (point 8); counting only the extra reads beyond the
   other samples, B340's are 52% deletions. A pooled test over all 25 long A/T runs finds no MSI-like sample in
   either cohort; B340's extra deletions there are on the forward strand only. Planted synthetic MSI is found in 74%
   of tumors when 5% of reads lose a base at every long A/T run and in all at 8% (`pooled_msi_report.md`).
4. **One possible inherited variant, in blood.** In VP_4251, 52% of reads (271/522, 48% and 54% per strand)
   carry PTEN A×6 → A×7, against ~3% in the other blood samples. Half the reads is what one changed copy from
   birth gives. The change breaks the PTEN protein (N323Kfs*2) and is seen in 6 public prostate cancers. A
   heritable broken PTEN copy would be clinically significant (PTEN hamartoma tumor syndrome), but this is one
   sample without a repeat and with no gnomAD record. ClinVar lists exactly this change, PTEN c.968dup
   (p.Asn323fs, ClinVar 156511), as **Pathogenic/Likely pathogenic** for Cowden syndrome / PTEN-related disorders
   (multiple submitters, no conflicts). It needs confirmation by another method on a new sample; we report it to
   the mentor rather than draw conclusions.
5. **Limit of the method.** Real prostate homopolymer frameshifts exist but are rare: the most common, APC A×6
   +1, is in 34 of ~4,900 patients (< 1%). At such spots the machine already misreads 2–9% of reads, so a real
   mutation must reach about 10% of reads to stand out (5% at clean spots). "No cancer mutation found" means
   none strong enough to rise above the machine noise. Detection limits per spot are in `two_cohort_report.md`.
   **Tested by spike-in:** the 16 known prostate homopolymer mutations, planted into our real reads one sample at a
   time and judged by the unchanged rules, are found in 28% of tumors at 5% of reads, 85% at 7.5%, 93% at 10% and all
   from 15%; at 50% they are labelled inherited-like in 99%. The planted levels where they are found match the
   calculated limits (`spike_in_report.md`).
6. **A published caller agrees.** Needlestack v2.0.0 (same idea, published form: robust negative binomial
   regression across each cohort) was run separately on tumors and blood. Its allele fractions match our counts
   (correlation 0.98). It calls the PTEN variant in VP_4251 at 50% with its maximum score, and the same four
   balanced B340 alleles we flag (ALK, 2× PIK3CA, MET). 27 of its 58 homopolymer calls come from barcode 018, and
   45 of 58 are one-sided by our strand test, which its own strand filter lets through. Its default settings,
   tuned for Illumina, do not see the 52% PTEN insertion at all, because Ion Torrent gives inserted homopolymer
   bases low quality; it has to be run with `-B -Q 0` (`needlestack_report.md`).
7. **In real prostate cancer, homopolymer mutations come in groups only when DNA repair is broken.** In 3,591
   public prostate cancers (duplicates across studies merged), 92 carry a homopolymer mutation at our panel spots and
   6 carry two or more, against ~1 expected by chance (shuffle test, p = 0.0007). All 6 are hypermutated (17–74
   mutations/Mb) and 2 have a truncated MSH2; without the 108 people with a repair sign no one has two. A tumor with
   a repair sign is ~10× more likely to carry a homopolymer mutation. Per spot: PTEN A×6 at 89717770 is hit mostly
   in repair-broken tumors (8 of 11 carriers), the VP_4251 spot mostly with normal repair (7 of 10). Our panel cannot
   test repair directly (no MSH2/MSH6/PMS2, one 110-base piece of MLH1, too small for mutation burden), so this is
   the reference picture B340 is compared with (`catalog_cooccurrence_report.md`).
8. **How the machine misreads.** Errors rise steeply with run length (A/T × 8: 23% of reads one or more bases short
   in the tumor run) and are mostly deletions: 63% of misread reads in the tumor run, 60% in the blood run, 71–81%
   in A/T runs of 6–8 (`error_pattern_report.md`). Since broken repair also gives mostly deletions, the MSI checks
   compare each sample with the other samples at the same sites instead (point 3).
9. **A known disease variant is not proof of a real one.** 8 of our 15 non-noise calls are exact ClinVar entries
   (`clinvar_hits.tsv`), e.g. PTEN c.170del (Pathogenic) at 11% in VP_3434, the noisy barcode-018 blood sample.
   Homopolymer frameshifts are what the machine produces and also what breaks tumor-suppressor genes, so a ClinVar
   match only adds weight when the reads already look real, as for VP_4251 (point 4).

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
- **Tumor B340.** This sample has 59 outlier calls in the separate QC summary, compared with a tumor
  median of 2. The saved classifier identifies ALK C×6 −1, PIK3CA C×5 −1 and MET T×4 +1 as
  `somatic_candidate` with pooled support of 10–15%. The two-cohort rules agree: all 8 tumor
  `somatic_candidate` calls (ALK, VHL, 2× PIK3CA, 2× FGFR3, MET, RB1; 7–16%) are in B340, all with
  `low` confidence because B340 is the noisy sample of the tumor cohort. The blood cohort has its own
  noisy sample, VP_3434 (48 outliers, cohort median 6).
  VP_3434 ranks 1st, 3rd and 1st in adequately covered blood for the three exact alleles. The shared index
  `018` and the ranks are descriptive. Sample identity, contamination and a shared run require
  independent evidence. NOTCH1 in B340 remains `uncertain` given strand disagreement and the distinct
  evidence assessments. PIK3CA passes a 5-point margin and becomes uncertain at 6 points.
- **Cancer or machine?** No recurrent tumor allele looks like prostate cancer. 494 alleles are
  systematic in both cohorts (`machine_shared`, e.g. ATM T×8 −1, PDGFRA G×4 −1, TP53 G×4 −1); 4 are
  systematic in tumors only (RB1 T×5 ±1, APC A×4 −1, KRAS T×4 −1) but carried by 19–28 tumors, while no
  homopolymer indel at these sites appears in the public prostate cohorts (`machine_tumor_run`, p < 1e-50).
  None is `possible_cancer`. The most frequent real prostate homopolymer frameshift, APC A×6 +1 (T1556Nfs*3),
  is in 34 of ~4,900 public tumors (< 1%); at that allele our tumors already carry 3.8% machine noise, so a
  real one must exceed ~10% to be seen. B340 shows it at 10.6%, but on one strand (30% forward, 4% reverse),
  so it is called noise. Detection limits for all known prostate frameshifts are in
  `results/two_cohort_report.md`.
- **Blood PTEN is a known cancer frameshift.** The VP_4251 PTEN A×6 +1 (N323Kfs*2) is reported in 8 public
  prostate cancers. At 52% on both strands in the blood of a woman without blood cancer, it would be a
  germline truncating PTEN variant if real. That would be clinically significant, so it needs independent
  confirmation (another method or another sample from the donor) before any conclusion.
- **Sample relationships.** B351 and B355 have similar profiles within each named comparison.
  The secondary tumor screen also uses name-based grouping for its replicate checks. These are descriptive
  comparisons with unresolved identity. Technical reproducibility requires verified same-material repeats.

[The classification notebook](notebooks/03_classification.ipynb) shows strand support, eligible blood
ranks, margin-by-margin decisions and the evidence needed to resolve each candidate. These cases describe
what the reads support. Clinical interpretation would require verified matched normals and independent
confirmation. gnomAD lookups distinguish records that are filtered, missing, unavailable or outside the
lookup shortlist. Those categories supply no reliable frequency. The synthetic check calibrates an
individual strand model on known counts. The cohort comparison reports agreement between methods.

Generated reports are in `results/strand_bias_report.md`, `results/two_cohort_report.md`, `results/depth_bootstrap_report.md`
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
Both reports start in fresh kernels and read local inputs. They require no FASTQ, BAM or population
downloads.

```bash
conda activate alt-hp
jupyter nbconvert --to notebook --execute --inplace notebooks/02_cohort.ipynb
jupyter nbconvert --to notebook --execute --inplace notebooks/03_classification.ipynb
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
