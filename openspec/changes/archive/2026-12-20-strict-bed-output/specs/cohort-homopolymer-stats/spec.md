## ADDED Requirements

### Requirement: Strict region list in the organisers' format
The step SHALL also write `results/homopolymer_hotspots_strict.bed`: the `bedDetail` track line, then exactly six tab-separated columns per line as in `Homopolymer_Hotspots_Example.bed` (chrom, start, end, name, `REF=<run>;OBS=<observed run>;ANCHOR=<base before the run>`, amplicon), with no header line. It SHALL contain only alleles whose length differs from the reference, in the same order as `homopolymer_hotspots.bed`.

#### Scenario: Reference length is not listed
- **WHEN** the lines for an 8-base T run are read
- **THEN** no line has `OBS` equal to `REF`, and deletions of the whole run appear as `OBS=`

#### Scenario: Same ranking as the detailed file
- **WHEN** the strict file is compared with `homopolymer_hotspots.bed` after removing reference-length lines and extra columns
- **THEN** the two are identical
