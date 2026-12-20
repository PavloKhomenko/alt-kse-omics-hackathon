## Context

ALT baseline is minimap2 sr on hg19. Positions and orientation are confounded.

## Goals / Non-Goals

Test local alignment sensitivity without claiming whole-genome remapping, flow causality or clinical interpretation.

## Decisions

- Use the frozen 59 G4 x 67 samples. Take all original primary MAPQ ≥20 records fetched within ±3 bp, including classifier failures. Preserve orientation, recover sequenced bases, assign unique observation IDs. Check original counts against archive.
- Compare BWA-MEM and minimap2 sr on identical merged ±1 kb hg19 windows. Include the archived genomic minimap2 arm to measure reference restriction sensitivity. Treat missing, low quality, wrong region and strand switches as exclusions.
- Compare one-base deletion Δ (reverse minus forward in percentage points) using sample medians, ≥25 observations per direction and arm. Check common reads separately, document support and attrition. Flag any sign flip or ≥5 pp median change in cases for review. Controls describe specificity.

## Risks / Trade-offs

Restricted windows may inflate mapping quality and omit alternative mappings. Read-site observations are dependent. Original unmapped reads cannot enter this test.
