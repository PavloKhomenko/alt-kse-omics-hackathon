"""Offline GIAB length-three recount with frozen cohort and per-strand parity."""
import argparse
import json
from statistics import median
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import pysam

import giab_pilot as pilot
from ion_offsets import read_offset
import hg002_repeats as son
import hg003 as father
from hg002_repeats import KEY, COUNTS

OUT = pilot.ROOT / "results/c_orientation"
FIRST = "SRR1767406"


def first_plan(sites):
    """The first HG002 run used ALT windows to discover nearby off-panel loci."""
    manifest = json.loads(pilot.MANIFEST.read_text())
    for filename, record in manifest["resources"].items():
        if isinstance(record, dict) and pilot.digest(pilot.CACHE / filename) != record["sha256"]:
            raise ValueError(f"Corrupt HG002 resource {filename}")
    intervals = pilot.OUT / "intervals.tsv"
    if pilot.digest(intervals) != manifest["intervals_sha256"]:
        raise ValueError("Initial interval map changed")
    df = pd.read_csv(intervals, sep="\t")
    df.loc[(df.status == "usable") & (df.genotype == "reference"), "reason"] = "pending"
    _, first, rest = pilot.batches(df, pilot.load_index(pilot.CACHE / "run.bai"))
    chunks = []
    for i, (offset, end, last, ids) in enumerate(first + rest):
        selected = sites.index[sites.window == i]
        if selected.empty:
            continue
        path = pilot.CACHE / f"{offset >> 16}-{end}.bgzf"
        if path.name not in manifest["resources"]:
            raise ValueError(f"Unverified window {path.name}")
        if not sites.loc[selected, "chrom"].eq(df.loc[ids[0], "chrom"]).all():
            raise ValueError("Incorrect pilot chromosome")
        chunks.append((path, offset, last, selected))
    header = b"".join((pilot.CACHE / name).read_bytes()
                      for name in ("0-262144.bgzf", "262144-2097152.bgzf"))
    return header, chunks


def plan(paths, spans):
    return paths[0].read_bytes(), [(p, offset, last, ids) for p, (offset, _, last, ids)
                                  in zip(paths[1:], spans, strict=True)]


def inputs():
    sites = son.cohort()
    with pysam.VariantFile(str(pilot.CACHE / "benchmark.vcf.gz")) as vcf:
        sites = pilot.screen(sites.assign(status="usable"), vcf)
    if not sites.genotype.eq("reference").all():
        raise ValueError("Frozen HG002 genotype eligibility changed")
    plans = {FIRST: first_plan(sites)}
    pins = json.loads((son.OUT / "ranges.json").read_text())
    for run in son.RUNS:
        _, paths, spans, provenance = son.resources(run, sites, False)
        if pins[run] != provenance:
            raise ValueError(f"HG002 manifest changed for {run}")
        plans[run] = plan(paths, spans)
    _, selected, sources, batches = father.acquire(False)
    if len(selected) != len(sites) or not selected.genotype.eq("reference").all():
        raise ValueError("Frozen HG003 genotype eligibility changed")
    cols = KEY + ["base"]
    pd.testing.assert_frame_equal(sites[cols].sort_values(KEY).reset_index(drop=True),
                                  selected[cols].sort_values(KEY).reset_index(drop=True))
    pins = json.loads((father.OUT / "sources.json").read_text())["runs"]
    for run, source in sources.items():
        paths, spans = batches[run]
        if pins[run]["url"] != source.log["urls"]["bam"] or pins[run]["sha256"] != {
                p.name: source.meta[p.name]["sha256"] for p in paths}:
            raise ValueError(f"HG003 manifest changed for {run}")
        plans[run] = plan(paths, spans)
    return sites, selected, plans


def count(site, reads, fa, controls=False):
    left = fa.fetch(site.chrom, site.start - 3, site.start).upper()
    right = fa.fetch(site.chrom, site.end, site.end + 3).upper()
    if fa.fetch(site.chrom, site.start, site.end).upper() != site.base * 4:
        raise ValueError("Reference mismatch")
    counts = dict.fromkeys([*COUNTS, "del_f", "del_r"], 0)
    offsets = {"f": [], "r": []}
    if controls:
        counts.update(ins_f=0, ins_r=0)
    for read in reads:
        if read.reference_end <= site.start - 3 or read.reference_start >= site.end + 3:
            continue
        outcome, length = pilot.classify(read, site.start, site.end, site.base, left, right)
        if outcome == "counted":
            suffix = "r" if read.is_reverse else "f"
            counts["dp_" + suffix] += 1
            counts["alt_" + suffix] += int(length != 4)
            counts["del_" + suffix] += int(length == 3)
            if controls:
                counts["ins_" + suffix] += int(length == 5)
                offsets[suffix].append(read_offset(read, site.start, site.end))
    if controls:
        for suffix, positions in offsets.items():
            counts["offset_" + suffix] = median(positions) if positions else None
    return counts


def recount(sites, header, chunks, fa, folder, controls=False):
    path = folder / "header.bam"
    path.write_bytes(header + pilot.EOF)
    compact = folder / "compact.bam"
    with pysam.AlignmentFile(str(path), "rb") as bam:
        if list(bam.references[:22]) != [f"chr{i}" for i in range(1, 23)] or any(
                fa.get_reference_length(c) != bam.get_reference_length(c) for c in bam.references[:22]):
            raise ValueError("Unexpected BAM contigs")
        with pysam.AlignmentFile(str(compact), "wb", reference_names=bam.references,
                                 reference_lengths=bam.lengths):
            pass
    prefix = compact.read_bytes()[:-len(pilot.EOF)]
    rows = {}
    for path, offset, last, ids in chunks:
        targets = sites.loc[ids]
        if not controls:
            targets = targets[targets.base.isin(["C", "G"])]
        if targets.empty:
            continue
        reads = pilot.read_window(path, prefix, offset, last, targets.chrom.iloc[0],
                                  targets.end.max() + 3, folder)
        for site in targets.itertuples():
            if site.Index in rows:
                raise ValueError("Repeated site")
            rows[site.Index] = count(site, reads, fa, controls)
    return sites.loc[list(rows), KEY + ["base", "genotype"]].join(pd.DataFrame.from_dict(rows, orient="index"))


def main(controls=False):
    sites, selected, plans = inputs()
    print("Verified frozen inputs", len(sites), len(plans), flush=True)
    frames = []
    subset = sites if controls else sites[sites.base.isin(["G", "C"])]
    with pysam.FastaFile(str(pilot.FASTA)) as fa, TemporaryDirectory() as tmp:
        father.verify_fasta(fa)
        for donor, targets, archive in [("HG002", sites, son.OUT), ("HG003", selected, father.OUT)]:
            expected = pd.read_csv(archive / "runs.tsv", sep="\t").merge(
                subset[KEY], on=KEY, validate="many_to_one")
            for run in sorted(expected.run.unique()):
                frame = recount(targets, *plans[run], fa, Path(tmp), controls)
                frame["qc"] = [pilot.depth_reason(a, b) for a, b in zip(frame.dp_f, frame.dp_r)]
                cols = [*COUNTS, "qc"]
                pd.testing.assert_frame_equal(frame.set_index(KEY)[cols].sort_index(),
                    expected[expected.run == run].set_index(KEY)[cols].sort_index(),
                    check_dtype=False, check_exact=True)
                frames.append(frame.assign(donor=donor, run=run))
                print(run, len(frame), "matched", flush=True)
    result = pd.concat(frames).sort_values(["donor", *KEY, "run"])
    if len(frames) != 8 or len(result) != 8 * len(subset):
        raise ValueError("Incomplete archive")
    folder = OUT
    if controls:
        previous = pd.read_csv(OUT / "counts.tsv", sep="\t")
        cg = result.loc[result.base.isin(["C", "G"]), previous.columns].reset_index(drop=True)
        pd.testing.assert_frame_equal(cg, previous, check_exact=True)
        result = result.merge(sites[KEY + ["window"]], on=KEY, validate="many_to_one")
        folder = OUT.parent / "c_controls"
    folder.mkdir(exist_ok=True)
    result.to_csv(folder / "counts.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true", help="Include A/T, insertions and offsets")
    main(parser.parse_args().controls)
