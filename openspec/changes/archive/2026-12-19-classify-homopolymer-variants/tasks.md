## 1. Inputs and background

- [x] 1.1 Add `scripts/classify_homopolymer_variants.py` with input validation, consistent locus and sample keys, and a documented output schema and ordering.
- [x] 1.2 Rebuild per-strand eligible counts and background summaries. Verify covered zeros, absent depth, and exclusion of the target and its technical replicates.
- [x] 1.3 Record available pairing evidence and accepted pairs as classifier inputs. Verify the same run can handle verified, unresolved, and insufficiently covered pairs.

## 2. Decisions and population lookup

- [x] 2.1 Implement the baseline noise rules and reason codes. Exercise recurrent strand bias, weak strand depth, high background, and excluded sites.
- [x] 2.2 Select an annotation shortlist using technical evidence. Generate and normalize VCF alleles and verify an insertion and deletion against hg19 before lookup.
- [x] 2.3 Build a reproducible population lookup table using versioned gnomAD evidence. Verify exact allele matching, accepted and filtered records, and unavailable and absent statuses.
- [x] 2.4 Apply origin rules and write `results/hp_variant_classification.tsv`. Check candidate and uncertain labels when tumor origin cannot be resolved and ensure every observed allele is retained.

## 3. Comparison and delivery

- [x] 3.1 Fit and score the beta-binomial alternative on held-out sample groups. Check calibration with synthetic counts and compare the baseline and model on the same observations.
- [x] 3.2 Build and execute `notebooks/03_classification.ipynb` with class counts, threshold sensitivity, concordance for any verified replicates, and evidence for PDGFRA and TP53, PTEN, and NOTCH1. Record the limits of the current BAM pairing screen and review discordant and unclassifiable calls.
- [x] 3.3 Verify deterministic reruns, reconcile output keys against the input allele table, and document commands, population resource provenance, and evaluation limits in the README.
