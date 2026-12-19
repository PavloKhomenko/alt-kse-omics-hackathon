"""Technical repeats of the frozen SRR1767406 screen. Network only with --fetch."""
import argparse
import hashlib
import json
from collections import defaultdict

import pandas as pd
import pysam

import giab_pilot as pilot

OUT = pilot.ROOT / "results/motifs"
CACHE = pilot.ROOT / "work/ml-review/offpanel"
PIN = "8f73d52c107b7ac2c5b64cca1bc8718e4b4a0239d534b94a5d47d239a129c600"
RUNS = {
    "SRR1767407": (24030, 60712906843, "c08297d52c8e381dad686799febb386f"),
    "SRR1767408": (24050, 56587888938, "ba704c734ca7081dcddc9aee9a3460d0"),
    "SRR1767409": (24038, 59914853644, "f654495498d083b860d3978aab1a7040"),
}
KEY = ["chrom", "start", "end"]
COUNTS = ["dp_f", "dp_r", "alt_f", "alt_r"]


def cohort():
    path = OUT / "cohort.tsv"
    if pilot.digest(path) != PIN:
        raise ValueError("Frozen off-panel cohort changed")
    df = pd.read_csv(path, sep="\t")
    return df.assign(amplicon=df.window, reason="pending")


def resources(run, df, fetch):
    suffix, size, md5 = RUNS[run]
    url = pilot.BAM.replace("SRR1767406", run).replace("24028", str(suffix))
    folder = CACHE / run
    t = pilot.Transfer(folder, limit=300_000_000 if fetch else 0, bam_url=url, bam_size=size)
    t.pins.clear()
    idx = CACHE / (run + ".bai")
    if not idx.exists():
        if not fetch and ("run.bai" not in t.meta or not (folder / "run.bai").exists()):
            raise FileNotFoundError("Missing index. Run with --fetch")
        idx = t.get("run.bai")
    if hashlib.md5(idx.read_bytes()).hexdigest() != md5:
        raise ValueError(f"Invalid index for {run}")
    _, first, rest = pilot.batches(df, pilot.load_index(idx), size)
    spans = first + rest
    ranges = [(0, 2097152)] + [(x >> 16, y) for x, y, _, _ in spans]
    paths = [t.get("bam", x, y) for x, y in ranges]
    print(run, "downloaded", t.log["bytes"], "cached hits", t.log["hits"], flush=True)
    return folder, paths, spans, dict(url=url, size=size, index_md5=md5,
        ranges={p.name: t.meta[p.name]["sha256"] for p in paths})


def measure_run(df, folder, paths, spans, fa):
    header = folder / "header.bam"
    header.write_bytes(paths[0].read_bytes() + pilot.EOF)
    short = folder / "short.bam"
    with pysam.AlignmentFile(str(header), "rb") as bam:
        if list(bam.references[:22]) != [f"chr{i}" for i in range(1, 23)] or any(
                fa.get_reference_length(c) != bam.get_reference_length(c) for c in bam.references[:22]):
            raise ValueError("Unexpected BAM reference")
        with pysam.AlignmentFile(str(short), "wb", reference_names=bam.references,
                                 reference_lengths=bam.lengths):
            pass
    prefix = short.read_bytes()[:-len(pilot.EOF)]
    rows = {}
    for path, (offset, _, last, ids) in zip(paths[1:], spans, strict=True):
        sites = df.loc[ids]
        records = pilot.read_window(path, prefix, offset, last, sites.chrom.iloc[0],
                                    sites.end.max()+3, folder)
        bins = defaultdict(list)
        for read in records:
            for k in range(read.reference_start//256, read.reference_end//256+1):
                bins[k].append(read)
        for site in sites.itertuples():
            rows[site.Index] = pilot.measure(site, bins[site.start//256], fa)
    counts = pd.DataFrame.from_dict(rows, orient="index").loc[df.index, COUNTS]
    return df[KEY].join(counts)


def annotate(counts, run):
    data = counts.copy()
    data["run"] = run
    data["qc"] = [pilot.depth_reason(f, r) for f, r in zip(data.dp_f, data.dp_r)]
    data["instability"] = ((data.alt_f + data.alt_r) / (data.dp_f + data.dp_r)).where(data.qc.eq("eligible"))
    return data


def main(fetch):
    df = cohort()
    resources_by_run = {r: resources(r, df, fetch) for r in RUNS}
    provenance = {r: v[-1] for r, v in resources_by_run.items()}
    manifest = OUT / "ranges.json"
    if manifest.exists() and json.loads(manifest.read_text()) != provenance:
        raise ValueError("Range provenance changed")
    frames = [annotate(df[KEY + COUNTS], "SRR1767406")]
    with pysam.FastaFile(str(pilot.FASTA)) as fa:
        for run, (folder, paths, spans, _) in resources_by_run.items():
            frames.append(annotate(measure_run(df, folder, paths, spans, fa), run))
    pd.concat(frames).to_csv(OUT / "runs.tsv", sep="\t", index=False)
    manifest.write_text(json.dumps(provenance, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    main(parser.parse_args().fetch)
