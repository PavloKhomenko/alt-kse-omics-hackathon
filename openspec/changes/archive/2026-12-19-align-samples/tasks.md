## 1. Alignment script

- [x] 1.1 Create `scripts/align_samples.py`: discover all FASTQ in `BioHackathon_ALT_2026/{tumor,blood}/`, derive sample stem and group, fail fast with a clear message if `work/hg19.mmi`, `hg19.fasta` or any input is missing
- [x] 1.2 Implement single-sample alignment: `minimap2 -ax sr -t 8 --secondary=no -R @RG(ID,SM,DS=group)` piped into `samtools sort` (capped memory) to `<stem>.tmp.bam`, index it, atomically rename index then BAM into `work/bam/`, log stderr to `work/bam/<stem>.log`, delete temp files on failure
- [x] 1.3 Skip samples whose final `.bam` and `.bam.bai` both exist; process samples sequentially; print per-sample wall time
- [x] 1.4 Run on one tumor sample only, record wall time and index-load share, and confirm peak RAM stays under ~14 GB; if index loading is over ~30% of the time, note it and decide on the mappy fallback before continuing
- [x] 1.5 Verify that sample's BAM: `samtools quickcheck` passes, the primary record count (`samtools view -c -F 0x900`) equals the FASTQ read count, the header `@RG` carries `SM` and `DS`, and no record has the duplicate flag

## 2. Full cohort alignment

- [x] 2.1 Run the alignment for all 67 samples in the background
- [x] 2.2 Interrupt test: stop the run mid-sample, restart, and confirm finished samples are skipped, no `.tmp.bam` remains at a final path, and the interrupted sample is redone
- [x] 2.3 Confirm 67 BAMs and 67 indexes exist (38 tumor, 29 blood), with `B351_26`/`B351_27` and `B355`/`B355_2` as separate BAMs

## 3. QC script

- [x] 3.1 Create `scripts/alignment_qc.py` with threshold constants at the top and one worker per sample (8 in parallel)
- [x] 3.2 Per-sample metrics: total reads, mapping rate, midpoint-based amplicon assignment (MAPQ ≥ 20, primary only), on-target rate, per-amplicon depth; write `results/amplicon_depth.tsv` (long format)
- [x] 3.3 Primer check: per sample, the share of assigned reads that extend more than 5 bp beyond an amplicon edge; add it as a column
- [x] 3.4 Soft-clip QC: for each homopolymer in `results/warmup_homopolymers.tsv`, count overlapping reads and reads soft-clipped within 5 bp; write `results/homopolymer_softclip.tsv` (long format)
- [x] 3.5 Apply thresholds, fill the `flags` column, write `results/alignment_qc.tsv`; print a cohort summary (flagged samples, primer verdict, top-10 homopolymers by clipped fraction)
- [x] 3.6 Add an assert-based self-check for midpoint assignment and edge-overhang arithmetic on hand-made intervals, run at script start

## 4. Verification and docs

- [x] 4.1 Cross-check QC against the EDA trial for `IonXpress_001-B301` and `IonXpress_001-VP_4251_HS_v2`: mapping and on-target rates within a few points of the EDA values
- [x] 4.2 Spot-check depth for 3 amplicons with `samtools view -c` on the region and confirm they agree with `amplicon_depth.tsv` within the expected midpoint-vs-overlap difference
- [x] 4.3 If any homopolymer has a cohort clipped fraction > 5%, look at 2–3 reads at that site, and record whether the bwa mem cross-check (design decision 1) is needed
- [x] 4.4 Update `README.md` with the two commands, expected runtime measured in 1.4/2.1, and the output tables
