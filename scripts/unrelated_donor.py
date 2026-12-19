"""Audit an unrelated-donor inventory using cached metadata only."""
import argparse
import csv
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/unrelated"


def qualify(inventory):
    """Select four independent, protocol-compatible runs before measuring outcomes."""
    groups = defaultdict(dict)
    for run in inventory["records"]:
        if (run.get("duplicate_of") or not run.get("available")
                or not inventory.get("benchmark")
                or run.get("donor") != inventory["donor"]
                or run.get("platform") != "Ion Torrent Proton"
                or run.get("capture") != "AmpliSeq Exome"
                or run.get("reference") != "GRCh37"
                or not all(run.get(key) for key in ("protocol_group", "library", "chemistry",
                                                    "study", "instrument_run", "md5", "bytes"))
                or run.get("protocol_distance") is None):
            continue
        group = groups[run["protocol_group"]]
        identity = run["instrument_run"]
        previous = group.get(identity)
        if previous is None or _run_order(run) < _run_order(previous):
            group[identity] = run

    for key, group in groups.items():
        distinct_files = {}
        for run in sorted(group.values(), key=_run_order):
            distinct_files.setdefault(run["md5"], run)
        groups[key] = distinct_files

    quartets = [sorted(group.values(), key=_run_order)[:4]
                for group in groups.values() if len(group) >= 4]
    selected = min(quartets, key=lambda group: tuple(map(_run_order, group)), default=[])
    return {
        "status": "eligible_for_measurement" if selected else "no_qualified_quartet",
        "locked_runs": [run["id"] for run in selected],
        "eligible_distinct_runs_by_protocol": {key: len(group) for key, group in sorted(groups.items())},
        "replication_verdict": None,
        "matched_coverage": None,
        "regional_ap_delta": None,
        "hits_at_20": None,
    }


def _run_order(run):
    return run["protocol_distance"], not run.get("indexed", False), run["id"]


def verify_metadata(cache, inventory):
    """Check the downloaded archive snapshots and estimate initial range bytes from the BAI."""
    import pysam

    import giab_pilot as pilot
    from hg003 import frozen_scores
    from hg003_qc import GRCH37_LENGTHS

    with (cache / "manifest.txt").open() as source:
        manifest, = csv.DictReader(source, delimiter="\t")
    with (cache / "ena.txt").open() as source:
        ena = {row["run_accession"]: row for row in csv.DictReader(source, delimiter="\t")}

    records = {run["id"]: run for run in inventory["records"]}
    bam = records[Path(manifest["BAM"]).name]
    for run, row in ena.items():
        if (row["fastq_md5"] != records[run]["md5"]
                or int(row["fastq_bytes"]) != records[run]["bytes"]
                or row["instrument_model"] != records[run]["platform"]):
            raise ValueError(f"ENA metadata changed for {run}")
    path = cache / "hg001.bai"
    index_md5 = hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest()
    if index_md5 != bam["index_md5"] or index_md5 != manifest["BAI_MD5"] or bam["md5"] != manifest["BAM_MD5"]:
        raise ValueError("GIAB index or manifest checksum differs")
    response = (cache / "hg001-response.txt").read_text()
    content_range = re.search(r"Content-Range: bytes 0-(\d+)/(\d+)", response, re.IGNORECASE)
    prefix = (cache / "hg001-header.bgzf").read_bytes()
    if not content_range or tuple(map(int, content_range.groups())) != (len(prefix) - 1, bam["bytes"]):
        raise ValueError("Unexpected BAM range")
    with tempfile.NamedTemporaryFile() as header_file:
        header_file.write(prefix + pilot.EOF)
        header_file.flush()
        with pysam.AlignmentFile(header_file.name, "rb", ignore_truncation=True) as alignment:
            header = alignment.header.to_dict()
            run_ids = sorted(set(re.findall(r"--run-id=(\w+)", alignment.text)))

    read_groups = header["RG"]
    group_runs = sorted({group["ID"].split(".")[0] for group in read_groups})
    if run_ids != [bam["instrument_run"]] or group_runs != run_ids:
        raise ValueError("GIAB read groups do not resolve to the expected instrument run")
    autosomes = [(f"chr{chrom['SN'].removeprefix('chr')}", chrom["LN"]) for chrom in header["SQ"][:22]]
    if autosomes != list(GRCH37_LENGTHS.items()):
        raise ValueError("Unexpected autosomal reference coordinates")
    for file, expected in {
        "giab.txt": [bam["id"], bam["id"] + ".bai", "README.txt"],
        "hg1.txt": ["HG001_GRCh37_1_22_v4.2.1_benchmark" + suffix for suffix in (".bed", ".vcf.gz", ".vcf.gz.tbi")],
    }.items():
        listing = (cache / file).read_text()
        if not all(name in listing for name in expected):
            raise ValueError(f"Missing expected archive entries in {file}")

    scores = frozen_scores()
    plan = scores.assign(amplicon=scores.index, reason="pending", ref_length=4)
    _, first, rest = pilot.batches(plan, pilot.load_index(path), bam["bytes"])
    ranges = first + rest
    return {
        "ena_run_ids": sorted(ena),
        "index_md5_verified": index_md5,
        "bam_md5_manifest_only": bam["md5"],
        "bam_header_prefix_bytes": len(prefix),
        "read_groups": len(read_groups),
        "instrument_run_ids": run_ids,
        "sample_labels": sorted({group["SM"] for group in read_groups}),
        "library_labels": sorted({group["LB"] for group in read_groups}),
        "platform_units": sorted({group["PU"] for group in read_groups}),
        "basecaller_versions": sorted({entry["VN"] for entry in header["PG"] if entry.get("PN") == "BaseCaller"}),
        "grch37_autosomal_lengths_match": True,
        "loci_in_range_plan": len(scores),
        "initial_range_count": len(ranges),
        "initial_range_bytes": sum(end - (offset >> 16) for offset, end, _, _ in ranges),
        "frozen_score_commit": "5fb9c0a",
        "actual_matched_coverage": None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--inventory", type=Path, default=OUT / "inventory.json")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    inventory = json.loads(args.inventory.read_text())
    verification = verify_metadata(args.cache, inventory)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, data in (("verification", verification), ("decision", qualify(inventory))):
        (args.out / f"{name}.json").write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
