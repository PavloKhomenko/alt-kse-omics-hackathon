"""Prepare verified ENA inputs for a coverage-gated external panel analysis."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work/prjeb20222"
OUT = ROOT / "results/prjeb20222"
MANIFEST = OUT / "manifest.tsv"
FIELDS = "run_accession,sample_accession,instrument_model,fastq_bytes,fastq_md5,fastq_ftp"
URL = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB20222"
       "&result=read_run&format=tsv&fields=" + FIELDS)


def fetch(url, path):
    subprocess.run(["curl", "--http1.1", "-fsSL", "--speed-time", "15", "--speed-limit", "10000",
                    "--proto", "=https", "--retry", "6", "--retry-all-errors", "--retry-delay", "2",
                    "--max-time", "180",
                    "-o", str(path), url], check=True)


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def select(records):
    samples, runs, digests = set(), set(), set()
    for r in sorted(records, key=lambda x: x["run_accession"]):
        run, sample = r["run_accession"], r["sample_accession"]
        if (not re.fullmatch(r"ERR\d+", run) or run in runs or not sample
                or r["instrument_model"] != "Ion Torrent PGM"
                or not re.fullmatch(r"[a-f0-9]{32}", r["fastq_md5"])
                or not re.fullmatch(r"ftp\.sra\.ebi\.ac\.uk/vol1/fastq/[A-Za-z0-9/]+/" + run
                                    + r"/" + run + r"\.fastq\.gz", r["fastq_ftp"])
                or int(r["fastq_bytes"]) <= 0):
            raise ValueError(f"Unexpected ENA metadata for {run}")
        runs.add(run)
        keep = sample not in samples and r["fastq_md5"] not in digests
        if keep:
            samples.add(sample)
            digests.add(r["fastq_md5"])
        yield {**{k: r[k] for k in FIELDS.split(",")}, "selected": int(keep),
               "pilot": int(keep and len(samples) <= 8)}


def prepare():
    ena = WORK / "ena.tsv"
    if not ena.exists():
        fetch(URL, ena)
    data = list(select(rows(ena)))
    if sum(r["pilot"] for r in data) != 8:
        raise ValueError("Incomplete pilot")
    with MANIFEST.open("x") as out:
        writer = csv.DictWriter(out, fieldnames=data[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def verified(path, r):
    if not path.exists() or path.stat().st_size != int(r["fastq_bytes"]):
        return False
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "md5").hexdigest() == r["fastq_md5"]


def download(r):
    path = WORK / (r["run_accession"] + ".fastq.gz")
    if not verified(path, r):
        tmp = path.with_suffix(".partial")
        fetch("https://" + r["fastq_ftp"], tmp)
        if not verified(tmp, r):
            raise ValueError(f"ENA size or checksum mismatch for {path.name}")
        tmp.replace(path)
    print("Verified", path.name, flush=True)


def selected(scope):
    data = rows(MANIFEST)
    if list(select(data)) != [{**r, "selected": int(r["selected"]), "pilot": int(r["pilot"])} for r in data]:
        raise ValueError("Manifest selection changed")
    pilot = [r for r in data if r["pilot"] == "1"]
    if len(pilot) != 8:
        raise ValueError("Expected eight pilot runs")
    if scope == "pilot":
        return pilot
    gate = json.loads((OUT / "gate.json").read_text())
    ids = {(r["run_accession"], r["sample_accession"]) for r in gate["per_sample"]}
    if gate["expand"] is not True or ids != {(r["run_accession"], r["sample_accession"]) for r in pilot}:
        raise ValueError("Coverage gate failed or was calculated for another pilot")
    return [r for r in data if r["selected"] == "1"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=["pilot", "full"])
    args = parser.parse_args()
    WORK.mkdir(exist_ok=True, parents=True)
    OUT.mkdir(exist_ok=True, parents=True)
    if not MANIFEST.exists():
        prepare()
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download, selected(args.scope)))
