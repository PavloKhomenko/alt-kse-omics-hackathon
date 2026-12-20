## Why

The task asks for the region list "in the correct format", and the organisers' example `Homopolymer_Hotspots_Example.bed` has exactly six columns and lists only lengths that differ from the reference. `homopolymer_hotspots.bed` adds a `#` header, 11 statistics columns and a reference-length line per site (444 lines), so a strict reader of the example format would reject or misread it.

## What Changes

- `cohort_stats.py` also writes `results/homopolymer_hotspots_strict.bed`: the track line, then six columns (chrom, start, end, name, `REF=;OBS=;ANCHOR=`, amplicon), only non-reference alleles, same ranking.
- `homopolymer_hotspots.bed` is unchanged (notebook 02 reads it).
- README names the strict file as the submission file.

## Capabilities

### Modified Capabilities

- `cohort-homopolymer-stats` — add the strict region list.

## Impact

One extra output file. Existing outputs stay byte-identical.
