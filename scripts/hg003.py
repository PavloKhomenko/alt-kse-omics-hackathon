"""Opt-in HG003 range acquisition and offline validation of frozen HG002 scores."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import urllib.request
import time

import numpy as np
import pandas as pd
import pysam

import giab_pilot as pilot
from hg002_repeats import KEY, COUNTS, annotate, measure_run

CACHE = pilot.ROOT / "work/hg003"
OUT = pilot.ROOT / "results/hg003"
FROZEN = pilot.ROOT / "results/recurrence"
FREEZE_HASH = "cd24878b0f1e94b56c3d93c730042f00a53c91e3291bafe70d1666a202bcacfb"
ROOT_URL = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/"
DONOR = "AshkenazimTrio/HG003_NA24149_father/"
BENCH = "HG003_GRCh37_1_22_v4.2.1_benchmark"
RELEASE = ROOT_URL + "release/" + DONOR + "NISTv4.2.1/GRCh37/"
RUNS = {
    "SRR1767411": (24022, 47022427677, "9c75e82d8546763f458305af8fcc326a"),
    "SRR1767414": (24046, 58285588550, "fa20692f6518ec2ef9a7d849e2df5ddf"),
    "SRR1767415": (24052, 54424517494, "e33946bc6a53d220aab2eb0d642dfd76"),
    "SRR1767417": (24096, 44813174591, "fe7e0c04e48f06306cf0bc7ecb5f4cb6"),
}


def frozen_scores(folder=FROZEN):
    manifest = folder / "freeze.json"
    scores = folder / "hg_scores.tsv"
    if (pilot.digest(manifest) != FREEZE_HASH or
            pilot.digest(scores) != json.loads(manifest.read_text())["outputs"][scores.name]):
        raise ValueError("HG002 freeze or score hash changed since 5fb9c0a")
    columns = KEY + ["base", "complete", "constant", "base_rate", "motif", "sequence", "combined"]
    return pd.read_csv(scores, sep="\t", usecols=columns,
                       converters={name: float for name in columns[-5:]})


def transfer(run, fetch):
    suffix, size, expected = RUNS[run]
    url = ROOT_URL + "data/" + DONOR + f"ion_exome/HG003_NA24149_{run}_IonXpress_022_rawlib_{suffix}.bam"
    index = CACHE / (run + ".bai")
    if fetch and not index.exists():
        download(url + ".bai", index, 12_000_000)
    if hashlib.md5(index.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Invalid BAI for {run}")
    t = pilot.Transfer(CACHE / run, limit=300_000_000 if fetch else 0, bam_url=url, bam_size=size)
    t.pins.clear()
    t.log.update(donor="HG003", run=run)
    return t


def block(t, start, end):
    name = f"{start}-{end}.bgzf"
    if not t.log["limit"] and (name not in t.meta or not (t.folder / name).is_file()):
        raise FileNotFoundError(f"Missing cached range {t.folder / name}. Use fetch to resume")
    for attempt in range(3):
        try:
            return t.get("bam", start, end)
        except OSError:
            if attempt == 2 or not t.log["limit"]:
                raise
            time.sleep(2**attempt)


def header(t):
    path = block(t, 0, 2097152)
    local = t.folder / "header.bam"
    local.write_bytes(path.read_bytes()+pilot.EOF)
    with pysam.AlignmentFile(str(local), "rb") as bam:
        return bam.header.to_dict()


REFERENCE = {
    BENCH+"_noinconsistent.bed": "3c12e461d0c509d30a0b5e07d2c486e7c729412ddd4d1b2f54284edc0a3c8e4f",
    BENCH+".vcf.gz": "8a8c7b0b971bb165b0656dd28dfff33c00575db08e740772f98edb3ba9092e9f",
    BENCH+".vcf.gz.tbi": "b52f8115ae92df784346091fb2afd901aab7339b76eb15a1e5ad495fa3e9e4f3",
}
GROUPS = dict(zip(RUNS, ("T4RAH", "LD2J1", "AIHY7", "W5BZA"), strict=True))


def check_header(run, info):
    from hg003_qc import GRCH37_LENGTHS
    if [(c["SN"], c["LN"]) for c in info["SQ"][:22]] != list(GRCH37_LENGTHS.items()):
        raise ValueError(f"Unexpected reference in {run}")
    groups = info["RG"]
    if (not groups or any(g["PL"] != "IONTORRENT" or g["ID"].split(".")[0] != GROUPS[run]
                         or g.get("SM") not in ("none", "HG003", "NA24149") for g in groups)
            or {p.get("VN") for p in info["PG"] if p.get("PN") == "BaseCaller"} != {"4.2-14/88431"}):
        raise ValueError(f"Unexpected read group or protocol in {run}")


def prepare(fetch):
    from hg003_qc import screen, BED_NAME
    scores = frozen_scores()
    CACHE.mkdir(exist_ok=True, parents=True)
    for name, pin in REFERENCE.items():
        if fetch and not (CACHE / name).exists():
            download(RELEASE + name, CACHE / name, 200_000_000)
        if pilot.digest(CACHE / name) != pin:
            raise ValueError(f"Unexpected reference bytes for {name}")
    sources = {run:transfer(run, fetch) for run in RUNS}
    for run,t in sources.items():
        check_header(run, header(t))
    sites = screen(scores, CACHE / BED_NAME, CACHE / (BENCH+".vcf.gz"))
    sites["context10"] = screen(scores, CACHE / BED_NAME, CACHE / (BENCH+".vcf.gz"), flank=10).genotype
    return sites, sources


def ranges(t, sites):
    run = t.log["run"]
    idx = pilot.load_index(CACHE / (run + ".bai"))
    # The grouping key affects only the fetch order. Each locus has a unique key.
    plan = sites.assign(amplicon=sites.index, reason="pending", ref_length=4)
    _, first, rest = pilot.batches(plan, idx, t.bam_size)
    spans = first + rest
    paths = [block(t, 0, 2097152)]
    for offset, end, _, _ in spans:
        paths.append(block(t, offset >> 16, end))
    print(run, "downloaded bytes", t.log["bytes"], "cache hits", t.log["hits"], flush=True)
    return paths, spans


def acquire(fetch):
    sites, sources = prepare(fetch)
    selected = sites.loc[sites.genotype.eq("reference")].copy()
    selected["ref_length"] = 4
    print("Reference sites", len(selected), flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        plans = dict(zip(sources, pool.map(lambda t: ranges(t, selected), sources.values()), strict=True))
    return sites, selected, sources, plans


def download(url, target, limit):
    tmp = target.with_suffix(target.suffix + ".part")
    with urllib.request.urlopen(url, timeout=60) as response:
        size = int(response.headers["Content-Length"])
        if response.status != 200 or not 0 < size <= limit:
            raise ValueError(f"Invalid response for {url}")
        with tmp.open("wb") as out:
            while out.tell() < size:
                chunk = response.read(min(262144, size - out.tell()))
                if not chunk:
                    break
                out.write(chunk)
    if tmp.stat().st_size != size:
        raise IOError(f"Truncated download {url}")
    tmp.replace(target)


def verify_fasta(fa):
    for i, expected in enumerate(pilot.M5, 1):
        chrom = f"chr{i}"
        checksum = hashlib.md5(usedforsecurity=False)
        for start in range(0, fa.get_reference_length(chrom), 2**22):
            checksum.update(fa.fetch(chrom, start, start+2**22).upper().encode())
        if checksum.hexdigest() != expected:
            raise ValueError(f"Sequence mismatch {chrom}")


def measure(fetch):
    sites, selected, sources, plans = acquire(fetch)
    manifest = dict(freeze_sha256=FREEZE_HASH, donor="HG003", assembly="GRCh37",
                    release=RELEASE, reference_sha256=REFERENCE, runs={})
    for run, t in sources.items():
        paths, spans = plans[run]
        manifest["runs"][run] = dict(url=t.log["urls"]["bam"], size=t.bam_size,
            index_md5=RUNS[run][2], read_group_prefix=GROUPS[run],
            sha256={p.name:t.meta[p.name]["sha256"] for p in paths})
    archived = OUT / "sources.json"
    if archived.exists() and json.loads(archived.read_text()) != manifest:
        raise ValueError("Resource mismatch with published HG003 ranges")
    frames = []
    with pysam.FastaFile(str(pilot.FASTA)) as fa:
        verify_fasta(fa)
        for run,t in sources.items():
            if len(selected):
                counts = measure_run(selected, t.folder, *plans[run], fa)
                measured = annotate(counts, run)
            else:
                measured = pd.DataFrame(columns=KEY+COUNTS+["run","qc","instability"])
            frame = sites[KEY+["genotype","context10"]].merge(measured, on=KEY, how="left",
                                                              validate="one_to_one")
            frame["run"] = run
            frame["qc"] = frame.qc.fillna(frame.genotype)
            frames.append(frame)
            print(run, frame.qc.value_counts().to_dict(), flush=True)
    OUT.mkdir(exist_ok=True, parents=True)
    pilot.write_json(archived, manifest)
    return pd.concat(frames, ignore_index=True)


def analyze(runs):
    from hg003_eval import evaluate_transfer
    scores = frozen_scores()
    context = runs[KEY+["context10"]].drop_duplicates()
    scores = scores.merge(context, on=KEY, how="left", validate="one_to_one")
    if scores.context10.isna().any():
        raise ValueError("Missing HG003 context screen")
    tables = evaluate_transfer(scores, runs)
    tables["runs"] = tables["runs"].merge(context, on=KEY, validate="many_to_one")
    # Secondary context check keeps the original five scores and primary decision fixed.
    eligible = scores[scores.context10.eq("reference")]
    if len(eligible):
        strict = evaluate_transfer(eligible, runs.merge(eligible[KEY], on=KEY, validate="many_to_one"))
        for name in ("summary", "metrics", "decision"):
            tables["context10_"+name] = strict[name]
    return tables


def main(mode):
    if mode == "report":
        checks = json.loads((OUT / "counts.json").read_text())
        for name in ("runs.tsv", "sources.json"):
            if pilot.digest(OUT / name) != checks[name]:
                raise ValueError(f"Archived HG003 input changed: {name}")
        runs = pd.read_csv(OUT / "runs.tsv", sep="\t", converters={
            "instability": lambda x: float(x) if x else np.nan})
    else:
        try:
            runs = measure(mode == "fetch")
        except (OSError, TimeoutError) as error:
            CACHE.mkdir(exist_ok=True, parents=True)
            pilot.write_json(CACHE / "failure.json", dict(verdict="insufficient_evidence", error=str(error)))
            raise
    tables = analyze(runs)
    for name, frame in tables.items():
        frame.to_csv(OUT / (name+".tsv"), index=False, sep="\t", float_format="%.15g")
    if mode != "report":
        pilot.write_json(OUT / "counts.json", {name: pilot.digest(OUT / name)
                                              for name in ("runs.tsv","sources.json")})
        if (CACHE / "failure.json").exists():
            (CACHE / "failure.json").replace(CACHE / "previous_failure.json")
    print(tables["summary"].to_string(index=False))
    print(tables["decision"].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["fetch","replay","report"])
    main(parser.parse_args().mode)
