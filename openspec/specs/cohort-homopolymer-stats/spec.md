# cohort-homopolymer-stats Specification

## Purpose

Turns per-read homopolymer length counts into cohort-level noise statistics and site quality calls, so that unstable
regions can be ranked and each sample's homopolymer alleles can be judged against a matching background.

## Requirements

### Requirement: Site QC with explicit, retained reasons
The step SHALL give every homopolymer in the warm-up table a status `usable` or `excluded` and a semicolon-separated list
of reasons, and SHALL keep excluded sites in every output with their reasons. A site SHALL be excluded when any of these
holds:
- `primer_edge`: the run crosses an amplicon edge;
- `too_long`: the reference run length is ≥ 10;
- `low_depth`: fewer than half the tumor samples reach 100 counted reads at the site.

A usable site SHALL additionally carry these flags when they apply:
- `single_strand`: in either group, < 10% of the site's counted reads are on one strand;
- `strand_artifact`: in tumor, the pooled reference-length fraction differs between strands by more than 0.3;
- `near_edge`: the run lies within 5 bp of an amplicon edge;
- `low_depth_blood`: fewer than half the blood samples reach 100 counted reads, so blood statistics at the site are thin.

#### Scenario: Primer-edge run
- **WHEN** a homopolymer has `crosses_edge` true in the warm-up table
- **THEN** its status is `excluded` and its reasons include `primer_edge`

#### Scenario: Long run
- **WHEN** the homopolymer is ERBB4 A×14 or NPM1 T×13
- **THEN** its status is `excluded` with reason `too_long`

#### Scenario: Thin blood does not exclude a tumor-measurable site
- **WHEN** a site has ≥ 100 counted reads in nearly all tumor samples but in few blood samples
- **THEN** its status is `usable` and its flags include `low_depth_blood`

#### Scenario: Systematic strand artefact stays usable
- **WHEN** a site has a reference-length fraction near 1 on the forward strand and near 0.13 on the reverse strand in tumor
- **THEN** its status is `usable` and its flags include `strand_artifact`

### Requirement: Backgrounds are per group
All cohort statistics SHALL be computed separately for tumor and blood, and a sample SHALL only be compared with the
background of its own group. Technical replicates SHALL each count as one sample.

#### Scenario: Blood is not tumor background
- **WHEN** the background for a tumor sample at a site is looked up
- **THEN** it is computed from tumor samples only

### Requirement: Cohort statistics per site and allele
The step SHALL write `results/hp_cohort_stats.tsv` with one row per site × group × observed length seen in that group.
Each row SHALL give the number of samples with ≥ 100 counted reads, the median and the 25th/75th percentiles of the
allele fraction over those samples, the median allele fraction per strand, and the number of samples whose allele
fraction exceeds the group median by ≥ 0.10. Each row SHALL also carry the site-level instability (median over samples of
1 − reference-length fraction) and the site's QC status.

#### Scenario: Instability ranking
- **WHEN** usable sites are sorted by tumor instability
- **THEN** the order puts 8-mers such as the ATM T×8 runs above typical 4-mers

#### Scenario: Low-depth samples are left out of a site's statistics
- **WHEN** a sample has fewer than 100 counted reads at a site
- **THEN** it does not contribute to that site's cohort statistics, and the sample count reflects this

### Requirement: Per-sample alleles against background
The step SHALL write `results/hp_sample_alleles.tsv` with one row per sample × site × non-reference observed length that
has at least one read. Each row SHALL give the depth, the allele fraction pooled and per strand, the depth per strand,
the group background (the group median allele fraction for that site and length), the excess over background, the
site's QC status and flags, and the sample's alignment-QC flags.

#### Scenario: Germline-looking insertion is visible
- **WHEN** the table is filtered for PTEN chr10:89720811 length 7 in blood sample VP_4251
- **THEN** the row shows an allele fraction near 0.5 on both strands against a background near 0.03

#### Scenario: QC-flagged sample is kept and marked
- **WHEN** rows for IonXpress_020-B343 are read
- **THEN** they are present and carry its `on_target` alignment-QC flag

### Requirement: Ranked region list in the organisers' format
The step SHALL write `results/homopolymer_hotspots.bed` as a `bedDetail` track. It SHALL have one line per site × observed
length seen in either group, sorted by tumor instability (most unstable first; excluded sites last). The first six
columns SHALL follow `Homopolymer_Hotspots_Example.bed`: chrom, start, end, name, `REF=<run>;OBS=<observed run>;ANCHOR=<base
before the run>`, amplicon. An empty `OBS` means the whole run is deleted. Extra columns SHALL carry the cohort statistics
for both groups and the QC status.

#### Scenario: Deletion allele line
- **WHEN** the line for a 7-base A run's 6-base allele is read
- **THEN** column 5 is `REF=AAAAAAA;OBS=AAAAAA;ANCHOR=<base before the run>`

### Requirement: Explanatory notebook
`notebooks/02_cohort.ipynb` SHALL run top to bottom from the result tables alone, without BAMs. It SHALL include a figure or table and a short Ukrainian interpretation for each of the following topics — site exclusion funnel, tumor versus blood differences and possible batch effects, homopolymers near and across amplicon edges, strand coverage and strand-specific error, the long-run problem, instability ranking, replicate concordance where verified, B343 and outlier alleles. It SHALL distinguish descriptive similarity from verified replication and leave biological origin unresolved without supporting evidence.

#### Scenario: Clean execution
- **WHEN** the notebook is executed with `jupyter nbconvert --execute`
- **THEN** it finishes without errors and its figures are stored in the notebook

#### Scenario: Unverified repeat samples
- **WHEN** the B351 or B355 comparisons lack verified replicate evidence
- **THEN** the report describes similarity only and draws no estimate of technical reproducibility from these comparisons

### Requirement: Reproducible and checkable
The step SHALL be one command, deterministic for the same inputs, and SHALL run an assert-based self-check of the QC
rules and the `REF/OBS/ANCHOR` formatting before reading the result tables.

#### Scenario: Re-run gives identical outputs
- **WHEN** the step is run twice
- **THEN** all four output files are byte-identical

### Requirement: Measurement coverage accounting
The report SHALL reconcile all warm-up intervals against the QC inventory and distinct ranked intervals, list missing intervals with exclusion reasons and eligible sample counts per group, and explain the effect of read rejection on measured fractions.

#### Scenario: No eligible measurements
- **WHEN** the current NPM1 13-base run has no samples reaching 100 counted reads
- **THEN** the report identifies it as unmeasurable, shows its read rejection breakdown and leaves instability unavailable

### Requirement: Strict region list in the organisers' format
The step SHALL also write `results/homopolymer_hotspots_strict.bed`: the `bedDetail` track line, then exactly six tab-separated columns per line as in `Homopolymer_Hotspots_Example.bed` (chrom, start, end, name, `REF=<run>;OBS=<observed run>;ANCHOR=<base before the run>`, amplicon), with no header line. It SHALL contain only alleles whose length differs from the reference, in the same order as `homopolymer_hotspots.bed`.

#### Scenario: Reference length is not listed
- **WHEN** the lines for an 8-base T run are read
- **THEN** no line has `OBS` equal to `REF`, and deletions of the whole run appear as `OBS=`

#### Scenario: Same ranking as the detailed file
- **WHEN** the strict file is compared with `homopolymer_hotspots.bed` after removing reference-length lines and extra columns
- **THEN** the two are identical
