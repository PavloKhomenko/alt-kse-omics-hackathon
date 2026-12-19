"""Extract ALT four-mer read offsets and check them against archived counts."""
import argparse
import gzip
import io
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path
from tempfile import NamedTemporaryFile

import pandas as pd
import pysam

from count_homopolymer_lengths import BAMS, FASTA, FLANK_BP, MIN_MAPQ, RES, ROOT, classify

SITE = ["chrom", "start", "end"]
COLUMNS = ["sample", "group", *SITE, "strand", "offset", "length", "n"]
COUNT_KEYS = [col for col in COLUMNS if col not in {"offset", "n"}]
OUTPUT = ROOT / "work/ml-review/offsets.tsv.gz"


def read_offset(read, start, end):
    """Count sequenced bases before the pure run in original read orientation."""
    reverse = read.is_reverse
    anchor = end if reverse else start - 1
    query_index = read.get_reference_positions(full_length=True).index(anchor)
    offset = read.query_length - query_index if reverse else query_index + 1
    operation, size = read.cigartuples[-1 if reverse else 0]
    return offset + size if operation == pysam.CHARD_CLIP else offset


def tally_sample(path, targets):
    counts = Counter()
    with pysam.AlignmentFile(str(path)) as bam:
        group = bam.header.to_dict()["RG"][0]
        for chrom, start, end, base, left, right in targets:
            for read in bam.fetch(chrom, start - FLANK_BP, end + FLANK_BP):
                if (read.is_unmapped or read.is_secondary or read.is_supplementary
                        or read.mapping_quality < MIN_MAPQ):
                    continue
                _, length = classify(read, start, end, base, left, right)
                if length is not None:
                    offset = read_offset(read, start, end)
                    strand = "-" if read.is_reverse else "+"
                    counts[chrom, start, end, strand, offset, length] += 1
    return [(group["SM"], group["DS"], *key, n) for key, n in counts.items()]


def require_parity(offset_counts, archive):
    actual = offset_counts.groupby(COUNT_KEYS, sort=True)["n"].sum()
    expected = archive.set_index(COUNT_KEYS)["n"].sort_index()
    if not expected.index.is_unique:
        raise ValueError("Duplicate archived length counts")
    pd.testing.assert_series_equal(actual, expected)


def write_counts(counts, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, prefix=f".{output.name}.", delete=False) as temp:
        temp_path = Path(temp.name)
    try:
        with temp_path.open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                    counts.to_csv(stream, sep="\t", index=False, lineterminator="\n")
        temp_path.replace(output)
    finally:
        temp_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    cohort = pd.read_csv(RES / "unexpected/scores.tsv", sep="\t")
    sites = cohort.loc[cohort.scenario.eq("short10"), [*SITE, "base"]].set_index(SITE).sort_index()
    if len(sites) != 295 or not sites.index.is_unique or not all(
        end - start == 4 for _, start, end in sites.index
    ):
        raise ValueError("Expected the 295 archived short10 four-mers")
    archive = pd.read_csv(RES / "hp_length_counts.tsv", sep="\t").merge(
        sites.reset_index(), on=[*SITE, "base"], validate="many_to_one",
    )
    samples = set(archive["sample"])
    bams = sorted(path for path in BAMS.glob("*.bam") if path.stem in samples)
    if len(samples) != 67 or {path.stem for path in bams} != samples:
        raise ValueError("Expected the 67 archived ALT samples and their indexed BAMs")
    with pysam.FastaFile(str(FASTA)) as fasta:
        targets = [
            (chrom, start, end, base,
             fasta.fetch(chrom, start - FLANK_BP, start).upper(),
             fasta.fetch(chrom, end, end + FLANK_BP).upper())
            for (chrom, start, end), base in sites["base"].items()
        ]
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = pool.map(tally_sample, bams, repeat(targets))
        for done, result in enumerate(jobs, start=1):
            rows.extend(result)
            if done % 10 == 0 or done == len(bams):
                print(f"Extracted {done}/{len(bams)} samples", flush=True)
    counts = pd.DataFrame(rows, columns=COLUMNS).sort_values(COLUMNS[:-1])
    require_parity(counts, archive)
    write_counts(counts, OUTPUT)
    print(f"{len(counts):,} offset rows, {counts.n.sum():,} reads; identical to {len(archive):,} archived length counts")


if __name__ == "__main__":
    main()
