# Signal or Noise? A 5-minute talk outline

10 slides at about 30 s each. Slides marked *(backup)* are cut first if time runs short.

---

## 1. Title and the answer in one line (10 s)
- **"Signal or Noise? Filtering homopolymer artifacts in an Ion Torrent cancer panel"**
- Main point: almost every length change in a homopolymer is machine noise. Out of ~60,000 tests, **4 alleles** pass every filter, and only **1** of them holds up clearly.

## 2. Data, alignment, Part 1 + 2 (30 s)
- Panel: 210 amplicons, 50 genes, hg19, ~25 kb.
- Two unrelated groups:
  - 38 prostate tumors (men, ~2,077× depth)
  - 29 blood samples (women without blood cancer, ~667× depth)
  - There are no matched tumor and blood pairs from the same person.
- Alignment: minimap2 `-ax sr`. The homopolymer length is measured between the fixed bases on each side (anchor to anchor).
- **Part 1:** 448 homopolymers of length ≥4 (lengths 4–8). After quality checks, **421 are usable**.
- **Part 2:** we measured the misread share for each sample and each site, then compared every value with the rest of its group.
- *Figure:* a small table of the longest homopolymers (`warmup_homopolymers.tsv`).

## 3. EDA: depth and errors (30 s)
- Depth: tumors are about 3× deeper than blood.
- Misreads per read: tumors 3.4%, blood 5.5%.
- Errors rise sharply with length. At A/T×8, **about 1 read in 4** is misread.
- Most homopolymers are on chr4. This follows how many amplicons the panel has there (FGFR3, PDGFRA/KIT/KDR, FBXW7), not the size of the chromosome.
- *Figures:* Dzvinka's accuracy-vs-length plot (`hp_length_counts_eda.ipynb`) and the depth per group.

## 4. What machine errors look like, and how we checked (40 s)
- **Mostly deletions:**
  - 63% of misreads in tumors and 60% in blood.
  - 71–81% in long A/T runs.
  - *Figure:* `error_pattern.png`.
- **Strand bias:** a real variant appears on both DNA strands. Many errors appear on one only. Examples:
  - PDGFRA G×4: 87% deletions on one strand vs 0.7% on the other.
  - The same pattern holds in blood.
- **Depth is not the cause:** we thinned tumors down to blood depth and the error gap stayed (1.98% vs 3.83%). So the run (sequencing batch) causes it.
- **One barcode is noisy:** barcode 018 is the noisiest sample in *both* runs (B340, VP_3434).
- **Not the aligner:** BWA-MEM and minimap2 give the same length on 4.9 M reads.

## 5. Method 1: two-group statistical rules (30 s)
- *Diagram:* the mermaid flowchart in the README.

```
reads at site → step 1: compare with own group (leave-one-out robust z)
              z ≥ 5, excess ≥ 5 pts, ≥ 10 alt reads, both strands?
              → step 2: compare with the other group
              also high there? → machine_shared (noise)
              ~50% / ~100%     → germline-like
              lower, tumor only → somatic candidate
```

- 494 alleles fall out as `machine_shared`. Only a small handful pass.

## 6. Method 2: Pavlo's classifier (30 s)
- Combines several signals for each allele:
  - the controls' distribution on each strand
  - a strand-balance test (Fisher with BH correction)
  - a per-sample noise flag
  - known patient cases (cBioPortal) and gnomAD
- Output: 53,482 noise, 7,482 uncertain, **3 somatic candidates, 1 likely germline**.
- *Figure:* labels by group as a bar chart, or the `hp_variant_classification.tsv` counts.

## 7. Method 3: Dzvinka's Shearwater and clustering (30 s)
- **Shearwater:**
  - Fits a beta-binomial model to the other samples.
  - Computes a Bayes factor for each strand.
  - The AND rule requires evidence on both strands.
- **Are our filters too strict?**
  - The AND rule (prior 1e-4) gives **3 calls out of ~97,000 tests**: PTEN, B340 ALK, B340 MET. These are the same as ours.
  - The OR rule (one strand is enough) gives 21 calls. The difference is entirely one-strand evidence, which is the machine's signature.
  - So an independent model finds nothing we missed.
- **Clustering** (UMAP, k-means, isolation forest): the same 4 alleles are the most isolated points.

## 8. Testing the methods themselves (30 s) *(backup if short of time)*
- **Planted mutations:** we moved real reads to a new length at a known VAF.
  - 5% → 29% found, 10% → 94% found, ≥15% → 100% found.
  - At 50% VAF, the allele is labelled inherited-like in 99% of tests.
  - *Figure:* `spike_in.png`.
- **MSI check:** mismatch-repair failure also causes mostly deletions. So we looked for *excess* deletions on both strands across all long A/T runs.
  - No sample is MSI-like. B340's signal is on one strand only, so it is a machine effect.
  - *Figure:* `pooled_msi.png`.
- **Public data:** 3,591 prostate cancer patients.
  - Patients with ≥2 homopolymer hits: 6 observed vs ~1 by chance (p = 0.0007).
  - All 6 are hypermutated (2 with a broken MSH2), so repeated hits point to MSI.

## 9. Other approaches and Pavlo's findings (30 s)
- **Needlestack (published caller):**
  - Agrees with us (r = 0.98).
  - PTEN QVAL = 1000.
  - Of its 58 homopolymer calls, 27 are on barcode 018 and 45 are strand-biased. Without our filters it would have reported them.
- **Pretrained DNA model (HyenaDNA, zero-shot):**
  - We wrote the script but did not run it because of the remote-code download.
  - Say this honestly, or drop the bullet.
- **ML on sequence context:**
  - Homopolymer length explains most of the error. Adding flanking sequence did not beat a length-only baseline on our panel.
  - It helped a little on GIAB HG002.
  - On a 20-site check budget, the model finds 3–4 of 6 unusual sites, versus 0.4 by chance.
- **Interesting findings:**
  - TP53: two deletions show up together in the *same read* more often than chance, in 38/38 tumors. This is reproduced on another panel (PRJEB20222).
  - The C vs G strand direction of deletions repeats on GIAB HG002 and HG003.

## 10. All methods side by side (30 s)

| Allele | Sample | 2-group rules | Classifier | Shearwater AND | Clustering | Needlestack | ClinVar | **Verdict** |
|---|---|---|---|---|---|---|---|---|
| PTEN A×6 +1 (c.968dup), VAF 52% | VP_4251 (blood) | germline-like, high | likely germline | ✅ BF≈1e-60 | most isolated | QVAL 1000 | **Pathogenic** (Cowden) | **real inherited variant** |
| ALK C×6 −1, 15% | B340 (tumor) | somatic, low (noisy sample) | somatic candidate | ✅ | isolated | PASS | VUS | uncertain (barcode 018) |
| MET T×4 +1, 11% | B340 | somatic, low | somatic candidate | ✅ | isolated | PASS | – | uncertain (barcode 018) |
| PIK3CA C×5 −1, 10% | B340 | somatic, low | somatic candidate | ❌ | isolated | PASS | – | likely noise |
| ~60,000 other tests | all | noise / machine_shared | noise / uncertain | ❌ | – | mostly strand-biased | – | **noise** |

- **Take-home:**
  1. Most homopolymer changes are machine noise (deletions, one strand, one run).
  2. Every method finds the same short list, so the filters are not too strict.
  3. The one real finding is a pathogenic germline PTEN variant in one blood donor. It should be reported to the mentor.
