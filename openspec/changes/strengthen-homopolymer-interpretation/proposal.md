## Why

The cohort notebook treats B351 and B355 as verified replicates while the classification notebook reports unresolved identity. All three somatic candidates occur in B340, and a blood sample shares elevated fractions for several of the same alleles, so the jury needs to see what evidence supports each interpretation and what remains unknown.

## What Changes

- **P0** Reconcile replicate, pairing and origin claims across both notebooks. Explain why recurrent ATM deletions, blood PTEN and strand-biased NOTCH1 warrant different conclusions.
- **P0** Compare each tumor candidate with every adequately covered blood sample, including VP_3434. Report depth, strand evidence and cohort ranks without inferring identity from an index.
- **P1** Show which individual signals survive threshold changes and explain which additional evidence could resolve biological origin.
- **P1** Account for excluded and unmeasurable runs in the interpretation, including the four sites absent from the current allele BED.

## Capabilities

### New Capabilities

None.

### Modified Capabilities

- `cohort-homopolymer-stats` — qualify sample relationships and reconcile measurement coverage with the ranked output.
- `homopolymer-variant-classification` — add cross-sample evidence, sensitivity by allele and follow-up guidance to the evaluation.

## Impact

Update notebooks 02 and 03 and README using existing local results and analysis helpers. Preserve classification rules, output schemas, BED records and ML inputs. No new dependencies, external lookups or ML work.
