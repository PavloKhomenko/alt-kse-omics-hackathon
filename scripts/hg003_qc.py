"""Screen frozen loci against the verified HG003 GRCh37 v4.2.1 benchmark."""

from bisect import bisect_right
from collections import defaultdict
import gzip
from pathlib import Path

import pysam


BED_NAME = "HG003_GRCh37_1_22_v4.2.1_benchmark_noinconsistent.bed"
GRCH37_LENGTHS = {
    f"chr{chrom}": length
    for chrom, length in enumerate((
        249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
        159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
        115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
        59128983, 63025520, 48129895, 51304566,
    ), start=1)
}


def _confidence_intervals(path):
    path = Path(path)
    if path.name.removesuffix(".gz") != BED_NAME:
        raise ValueError("Expected the HG003 GRCh37 v4.2.1 confidence BED")

    intervals = defaultdict(list)
    open_bed = gzip.open if path.suffix == ".gz" else open
    with open_bed(path, "rt") as bed:
        for line_number, line in enumerate(bed, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            try:
                chrom, start, end = line.split()[:3]
                chrom = f"chr{chrom.removeprefix('chr')}"
                start, end = int(start), int(end)
                if not 0 <= start < end <= GRCH37_LENGTHS[chrom]:
                    raise ValueError
            except (KeyError, ValueError) as error:
                raise ValueError(f"Invalid confidence BED interval at line {line_number}") from error
            intervals[chrom].append((start, end))
    if not intervals:
        raise ValueError("Empty HG003 confidence BED")

    for chrom, rows in intervals.items():
        merged = []
        for start, end in sorted(rows):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], end))
            else:
                merged.append((start, end))
        intervals[chrom] = merged
    return intervals


def _benchmark_contig(vcf, chrom):
    if chrom not in GRCH37_LENGTHS:
        raise ValueError(f"Expected a GRCh37 autosome, got {chrom}")
    name = chrom if chrom in vcf.header.contigs else chrom.removeprefix("chr")
    contig = vcf.header.contigs.get(name)
    if contig is None or contig.length != GRCH37_LENGTHS[chrom]:
        raise ValueError(f"Unexpected HG003 benchmark reference length for {chrom}")
    return name


def _genotype(vcf, contig, start, end):
    ambiguous = False
    # A VCF insertion can begin at the left boundary with its anchor outside it.
    for record in vcf.fetch(contig, max(0, start - 1), end):
        alts = record.alts or ()
        overlapping = record.stop > start
        if not overlapping and not any(len(alt) > len(record.ref) for alt in alts):
            continue
        gt = record.samples["HG003"].get("GT")
        if (gt is None or len(gt) != 2 or any(a is None or not 0 <= a <= len(alts) for a in gt)
                or tuple(record.filter) != ("PASS",)):
            ambiguous = True
            continue
        called_alts = [alts[a - 1] for a in gt if a]
        if not overlapping:
            called_alts = [alt for alt in called_alts if len(alt) > len(record.ref)]
        if any(alt not in {"<NON_REF>", "<*>"} for alt in called_alts):
            return "variant"
        if called_alts:
            ambiguous = True
    return "ambiguous" if ambiguous else "reference"


def screen(scores, bed_path, vcf_path, flank=3):
    """Return a copy of scores with a genotype status for each repeat and its flanks.

    Use a confidence BED verified against the HG003 release before calling this
    function. The BED format carries no donor or assembly identity in its rows.
    """
    with pysam.VariantFile(str(vcf_path)) as vcf:
        if tuple(vcf.header.samples) != ("HG003",):
            raise ValueError("Expected a benchmark VCF with only the HG003 sample")
        if vcf.index is None:
            raise ValueError("Expected an indexed HG003 benchmark VCF")

        contigs = {chrom: _benchmark_contig(vcf, chrom) for chrom in scores["chrom"].unique()}
        confidence = _confidence_intervals(bed_path)
        statuses = []
        for chrom, start, end in scores[["chrom", "start", "end"]].itertuples(index=False, name=None):
            if not 0 <= start < end <= GRCH37_LENGTHS[chrom]:
                raise ValueError(f"Invalid score locus {chrom}:{start}-{end}")
            start, end = start - flank, end + flank
            intervals = confidence.get(chrom, ())
            index = bisect_right(intervals, start, key=lambda interval: interval[0]) - 1
            if index < 0 or intervals[index][1] < end:
                statuses.append("outside_benchmark")
            else:
                statuses.append(_genotype(vcf, contigs[chrom], start, end))
    return scores.assign(genotype=statuses)
