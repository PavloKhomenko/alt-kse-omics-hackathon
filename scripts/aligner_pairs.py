"""Local, read-paired alignment sensitivity on ALT G4s. No BAMs are modified."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import pysam

from count_homopolymer_lengths import BAMS, FASTA, FLANK_BP, MIN_MAPQ, RES, ROOT, classify
from ion_offsets import write_counts

WORK = ROOT / "work/realign"
ARCHIVE = RES / "realign/transitions.tsv.gz"
SITE = ["chrom", "start", "end"]
KEY = ["sample", "group", *SITE, "strand"]
ARMS = ["original", "mini", "bwa"]


def windows(sites):
    merged = []
    for chrom, start, end in sorted(sites):
        lo, hi = max(0, start - 1000), end + 1000
        if merged and merged[-1][0] == chrom and merged[-1][2] >= lo:
            merged[-1][2] = max(hi, merged[-1][2])
        else:
            merged.append([chrom, lo, hi])
    return merged


def prepare(sites, panel):
    targets = {}
    with pysam.FastaFile(str(FASTA)) as fa, panel.open("w") as out:
        for i, (chrom, lo, hi) in enumerate(windows(sites)):
            seq = fa.fetch(chrom, lo, hi).upper()
            out.write(f">w{i}\n{seq}\n")
            for c, start, end in sites:
                if c == chrom and lo <= start and end <= hi:
                    a, b = start - lo, end - lo
                    if seq[a:b] != "GGGG":
                        raise ValueError("Unexpected reference")
                    targets[c, start, end] = (f"w{i}", a, b, "G", seq[a-FLANK_BP:a], seq[b:b+FLANK_BP])
    subprocess.run(["bwa", "index", str(panel)], check=True)
    return targets


def outcome(read, args):
    reason, length = classify(read, *args)
    return str(length) if length is not None else reason


def evaluate(read, target, strand):
    if read.is_unmapped:
        return "unmapped"
    if read.mapping_quality < MIN_MAPQ:
        return "low_mapq"
    if read.reference_name != target[0]:
        return "other_window"
    if read.is_reverse != (strand == "-"):
        return "switched"
    return outcome(read, target[1:])


def align(cmd, folder, observations, targets):
    sam = folder / "local.sam"
    with sam.open("wb") as out, (folder / "log").open("wb") as log:
        proc = subprocess.run(cmd, stdout=out, stderr=log)
    if proc.returncode:
        raise RuntimeError((folder / "log").read_text()[-1000:])
    calls = [None] * len(observations)
    with pysam.AlignmentFile(str(sam), "r") as records:
        for read in records:
            if read.is_secondary or read.is_supplementary:
                continue
            idx = int(read.query_name)
            if idx < 0 or idx >= len(calls) or calls[idx] is not None:
                raise ValueError("Invalid or repeated primary ID")
            site, strand, _ = observations[idx]
            calls[idx] = evaluate(read, targets[site], strand)
    if None in calls:
        raise ValueError("Missing primary record")
    return calls


def tally(path, targets, panel):
    observations = []
    with TemporaryDirectory(dir=panel.parent) as tmp:
        folder = Path(tmp)
        fq = folder / "reads.fq"
        with pysam.AlignmentFile(str(path)) as bam, fq.open("w") as out:
            rg = bam.header.to_dict()["RG"][0]
            for site, target in targets.items():
                chrom, a, b = site
                for r in bam.fetch(chrom, a - FLANK_BP, b + FLANK_BP):
                    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < MIN_MAPQ:
                        continue
                    if any(op == pysam.CHARD_CLIP for op, _ in r.cigartuples):
                        raise ValueError("Incomplete primary sequence")
                    quality = r.qual[::-1] if r.is_reverse else r.qual
                    out.write(f"@{len(observations)}\n{r.get_forward_sequence()}\n+\n{quality}\n")
                    original = outcome(r, (a, b, *target[3:]))
                    observations.append((site, "-" if r.is_reverse else "+", original))
        mini = align(["minimap2", "-ax", "sr", "-t", "1", "--secondary=no", panel, fq],
                     folder, observations, targets)
        bwa = align(["bwa", "mem", "-t", "1", panel, fq], folder, observations, targets)
    counts = Counter((*site, strand, orig, m, b)
                     for (site, strand, orig), m, b in zip(observations, mini, bwa, strict=True))
    return [(rg["SM"], rg["DS"], *key, n) for key, n in counts.items()]


def reconcile(df, sites):
    lengths = pd.read_csv(RES / "hp_length_counts.tsv", sep="\t").merge(sites, on=SITE)
    valid = df.original.str.isdecimal()
    obs = df[valid].assign(length=df.loc[valid, "original"].astype(int))
    keys = [*KEY, "length"]
    pd.testing.assert_series_equal(obs.groupby(keys).n.sum(), lengths.set_index(keys).n.sort_index())
    filters = pd.read_csv(RES / "hp_read_filter.tsv", sep="\t").merge(sites, on=SITE)
    # The archive includes empty strand cells. Compare their zero counts too.
    expected = filters.set_index(KEY).filter(regex="^n_").sort_index()
    eligible = df.groupby(KEY).n.sum().rename("n_eligible")
    if not eligible.index.isin(expected.index).all():
        raise ValueError("Unexpected sample/site/strand")
    pd.testing.assert_series_equal(eligible.reindex(expected.index, fill_value=0), expected.pop("n_eligible"))
    expected.columns = expected.columns.str[2:]
    actual = df.assign(reason=df.original.mask(valid, "counted")).groupby([*KEY, "reason"]).n.sum()
    actual = actual.unstack(fill_value=0).rename_axis(columns=None)
    actual = actual.reindex(expected.index, fill_value=0)
    pd.testing.assert_frame_equal(actual.sort_index(axis=1), expected.sort_index(axis=1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    meta = pd.read_csv(RES / "mechanisms/sites.tsv", sep="\t")
    sites = meta.loc[meta.base == "G", SITE].drop_duplicates()
    paths = sorted(BAMS.glob("*.bam"))
    if len(sites) != 59 or len(paths) != 67:
        raise ValueError("Expected archived ALT G4 panel and samples")
    WORK.mkdir(exist_ok=True)
    rows = []
    with TemporaryDirectory(dir=WORK) as tmp:
        panel = Path(tmp) / "panel.fa"
        targets = prepare(list(sites.itertuples(index=False, name=None)), panel)
        with ProcessPoolExecutor(args.workers) as pool:
            for i, batch in enumerate(pool.map(tally, paths, repeat(targets), repeat(panel)), 1):
                rows.extend(batch)
                print(i, paths[i-1].stem, sum(row[-1] for row in batch), flush=True)
    df = pd.DataFrame(rows, columns=[*KEY, *ARMS, "n"]).sort_values([*KEY, *ARMS])
    reconcile(df, sites)
    write_counts(df, ARCHIVE)
    print("Verified", df.n.sum(), "read-site observations")


if __name__ == "__main__":
    main()
