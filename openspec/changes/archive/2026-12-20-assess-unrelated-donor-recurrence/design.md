## Context

HG003 improved mean chromosome AP by 0.057 over the base control. The combined ranking found only 3 of 32 positives in 20 reviews. Motifs alone led on mean AP. Preserve both perspectives and the original comparison.

## Goals / Non-Goals

Test a donor outside the HG002 family with the same recurrence endpoint. Exclude model changes, synthetic replicates, mixed capture methods and HG005.

## Decisions

1. Reconcile the GIAB HG001 Ion exome manifest, SRP155134 and published technical repeat series with live archive metadata. Record URLs, access date, donor aliases, study and library, chemistry, read groups, checksums, reference, genotype evidence, estimated bytes and availability. Search other public reference donors if needed.
2. Accept only four traceable distinct runs of one donor and comparable Ion Proton AmpliSeq protocol, with donor-specific benchmark and compatible genomic coordinates. Resolve multiple exports of the same run. Prioritize closest protocol match then indexed access then lexical run IDs, before observing instability.
3. If qualified, lock accessions and the HG002 held-chromosome scores from 5fb9c0a. Apply the HG003 filters and matched primary population. Report coverage losses, donor agreement, mean regional AP delta against base prevalence with paired bootstrap, sequence and motif controls and fractional hits at 20. Retain the same positive-delta, majority-win and top-20 improvement criteria.
4. If no quartet qualifies, publish the checked inventory and a concrete fallback question for a different endpoint. Keep single-run or cross-protocol data out of the recurrence conclusion.

## Risks / Trade-offs

Missing metadata can prevent reliable identification of replicates. Distinguish inaccessible, incompatible and unresolved sources. A negative search result applies only to the audited sources.
