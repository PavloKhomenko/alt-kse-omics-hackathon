## Why

The panel now has per-strand homopolymer counts and a ranked map of unstable sites. The remaining task is to turn each observed allele into an explainable classification even when technical evidence is weak or the tumor–blood pairing is unresolved.

## What Changes

- Produce a per-sample, per-allele table with a noise assessment, an origin assessment, and the observations and reasons supporting them.
- Use transparent rules with a same-group, strand-specific background. Assess how much a beta-binomial background changes the results on held-out samples.
- Annotate a shortlist with exact normalized gnomAD matches and retain the lookup status. Document what evidence is available about tumor–blood pairing and how it affects interpretation.
- Explain representative artifacts, germline-like observations, somatic candidates, and unresolved cases in a reproducible notebook. Define a small Mutect2 comparison as an optional follow-up when suitable inputs are available.

## Capabilities

### New Capabilities

- `homopolymer-variant-classification` — classify observed length changes, record evidence and population annotations, and evaluate the classifications on the panel.

### Modified Capabilities

## Impact

Adds a classifier, a classification TSV, and an evaluation notebook. Inputs are the existing count, depth and QC tables, the hg19 reference, and a versioned population resource for annotation.
