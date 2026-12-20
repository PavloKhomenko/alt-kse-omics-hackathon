## Context

### Research snapshot, 2026-12-19

[GIAB study](https://www.nature.com/articles/sdata201625) and [provider notes](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/ion_exome/README_Ion_GIAB_20150508.txt) describe four reference samples with four Ion Proton runs each, mapped to hg19 by Torrent Suite 4.2. The reported 256× mean across targets cannot establish depth at ALT loci. Several donors are related.

Live ENA read-run metadata returned these accession groups. Sizes are decimal GB of compressed FASTQ.

| Donor | Experiment | Runs | GB |
|---|---|---|---:|
| HG002 | [SRX847094](https://www.ebi.ac.uk/ena/browser/view/SRX847094) | SRR1767406–09 | 39.45 |
| HG003 | [SRX848742](https://www.ebi.ac.uk/ena/browser/view/SRX848742) | SRR1767411, 14, 15, 17 | 34.96 |
| HG004 | [SRX848743](https://www.ebi.ac.uk/ena/browser/view/SRX848743) | SRR1767448–51 | 37.54 |
| HG005 | [SRX848744](https://www.ebi.ac.uk/ena/browser/view/SRX848744) | SRR1767452–55 | 38.08 |

Total 150,029,328,009 bytes exceeds the observed 119 GiB free before temporary files. [SRX326642](https://www.ebi.ac.uk/ena/browser/view/SRX326642) is a separate PGM run and excluded. SRR1767406 alone has 82,654,309 reads versus 24,936,275 across ALT. Its 9.20 GB compressed FASTQ takes at least 12.3 minutes at 100 Mbit/s before alignment. ALT timings include repeated index loads and cannot predict external runtime.

The [NCBI directory](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/ion_exome/) exposes HG002_NA24385_SRR1767406_IonXpress_020_rawlib_24028.bam and its .bai. A 64 KiB probe returned HTTP 206 of 53,730,862,860 bytes, coordinate sorting and chr1 length 249250621. The index returned BAI magic. The [HG002 GRCh37 v4.2.1 benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh37/) includes a 9.3M BED, 168M VCF and its tabix index. The [confidence BED](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh37/HG002_GRCh37_1_22_v4.2.1_benchmark_noinconsistent.bed) fully contains 440/448 ALT intervals with three flanking bases per side, including 414/421 usable loci. Six usable PTEN and one RB1 interval fall outside. No genotype or per-locus read depth was measured during planning.

## Goals / Non-Goals

Estimate transfer across assays at shared coordinates. Separate this from generalization to new amplicons. One run cannot establish population variability, clinical accuracy or independent replication. No full downloads of BAM/FASTQ, retraining, synthetic training rows or automatic expansion to additional runs.

## Decisions

1. **Bound transport.** Pin source paths, versions, file identifiers and local checksums. Cache benchmark resources and BAI separately. Use indexed byte windows for BAM, merging overlapping requests and checking ranges and file identity. Reject full responses before reading their bodies. Start with ten distinct amplicons selected deterministically across lengths. Record bytes, elapsed time, cache hits and counted depth. Estimate remaining cost from index spans and observed timings. Default pilot limits are 2 GiB total transfer and 30 minutes including retries. These are hackathon planning choices. On exhaustion save resumable partial status and suppress panel metrics.
2. **Check reference eligibility.** Use 0-based half-open intervals and explicit chr aliases. Check chromosome lengths and sequence identity against GRCh37 primary autosomes across the run and both three-base flanks. Require complete benchmark containment and exclude ambiguous calls or overlapping non-reference variants, including anchored insertions and deletions spanning a boundary. Use the benchmark VCF with its matching BED. Missing resource data cannot establish a reference genotype.
3. **Keep measurements separate.** Existing align_samples.py expects ALT FASTQ and assigns tumor/blood read groups. count_homopolymer_lengths.py reads the first RG and writes shared outputs. Use a separate reader with explicit donor/run identity and reuse the read classification logic, MAPQ ≥20, anchor checks and rejection accounting. Record per-strand denominators. Require ≥100 counted reads total and ≥25 per strand for primary comparison. Report strand failures separately. Compare one minus reference fraction against each available group median once per locus. Never assign ALT amplicon geometry to the exome assay.
4. **Freeze evaluation.** Assign 421 usable ALT sites to five fixed folds by amplicon, balanced by site count before inspecting external outcomes. Compute training-only median tumor instability by length and use the closest training length (shorter on ties) when absent. Accept optional frozen predictions keyed by chromosome, start, end, amplicon, fold and model with training split provenance. Require pre-sequencing sequence features only for transfer. Score ALT and the eligible HG002 subset separately. Report MAE in points, Spearman, sample sizes by length and paired model-minus-baseline MAE intervals from 1,000 seeded amplicon bootstrap draws. Mark undefined statistics explicitly. No model selection on HG002.
5. **Stress tests.** Keep synthetic tabular cases isolated. Test null context and length-only effects, missing measurements, tied ranks and a fold missing long runs. Discuss all six previously identified high-instability G×4 cases, including exclusions, as exploratory findings.

## Risks / Trade-offs

- Different chemistry, target geometry, alignment and donor → describe agreement and disagreement without causal attribution.
- QC-dependent selection → show the full interval funnel and retained counts by length. Keep repeated allele rows and resamples out of independent sample counts.
- Few long-run groups → show both eight-mer amplicons separately and limit extrapolation.
- Remote access or model unavailable → keep offline tests and the ALT baseline runnable and state which comparisons remain unavailable.

## Migration Plan

Add an opt-in pilot and regenerate its report from cached aggregates. Removing the isolated pilot outputs and entry point leaves existing ALT workflows intact.
