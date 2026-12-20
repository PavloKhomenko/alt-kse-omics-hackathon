## Context

The existing short10 comparison identified 6 of 295 ALT four-mers at ≥10% tumor instability, all G4. Tumor and blood differ in several respects. Prior analysis used motif counts. Alignment BAMs were recreated from FASTQ.

## Goals / Non-Goals

Quantify which patterns recur across samples, and whether read position can be disentangled from direction. Avoid causal, diagnostic and raw-flow claims without matching evidence. Keep post-sequencing features outside design-time ML.

## Decisions

1. Track sources by stable identifiers, evidence type, use, limitations, and links to results or future tests.
2. Reuse the existing read classifier and count filters. On each strand measure bases before the run from the sequenced 5′ end using the adjacent anchor. This avoids using a midpoint affected by the observed run length. Reconcile counts by sample, site and strand. Separate deletions, insertions and exact length, with one-base changes identified.
3. Compare cohort medians of within-sample proportions for all 295 sites, retaining sample denominators. For G4 compare six cases to the other 53, check positional overlap across strands and within-sample same-strand variation. Report insufficient support explicitly. Describe TP53, PTEN, PDGFRA, KDR and STK11 individually.
4. Compare both vendor tables using the public ErrorMotifs scoring logic where recoverable. Check against published implementation conventions, report differences and avoid treating scores as calibrated ALT risks. Evaluate orientation on one-base deletions and fixed-budget ranking.
5. Audit ALT and cached GIAB metadata for actual flow information. Only use a flow order for the read group it belongs to. Record unresolved hypotheses and plan the next step from evidence.

## Risks / Trade-offs

Fixed amplicon geometry can confound strand with position. Multiple reads from a sample do not constitute independent biological replicates. Association in a known case series does not validate classification.
