"""Count ALT homopolymer lengths in external-panel BAMs and evaluate the pilot gate."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile

import pysam

from prjeb_input import selected
from count_homopolymer_lengths import FLANK_BP, MIN_MAPQ, classify

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "prjeb20222"
WORK = ROOT / "work" / "prjeb20222"
SITES = ROOT / "results" / "warmup_homopolymers.tsv"
HITS = ROOT / "results" / "strand_by_length" / "four_mer_hits.tsv"
RET = ("chr10", 43613771, 43613775)
RET_SNP_POS0 = 43613842
MIN_SNP_BASEQ = 20
MIN_STRAND_DEPTH = 25
MIN_HITS = 5
MIN_PILOT_SAMPLES = 4
COUNT_FIELDS = "run_accession chrom start end dp_f dp_r del_f del_r nonref".split()
COVERAGE_FIELDS = "chrom start end gene dp_f dp_r n_any n_both_25 is_hit".split()


@dataclass(frozen=True)
class Site:
    chrom: str
    start: int
    end: int
    gene: str
    base: str
    left: str
    right: str

    @property
    def key(self):
        return self.chrom, self.start, self.end


def read_tsv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def load_panel():
    sites = [
        Site(r["chrom"], int(r["start"]), int(r["end"]), r["gene"], r["base"],
             r["left_flank"][-FLANK_BP:], r["right_flank"][:FLANK_BP])
        for r in read_tsv(SITES)
    ]
    keys = {site.key for site in sites}
    hits = {(r["chrom"], int(r["start"]), int(r["end"])) for r in read_tsv(HITS)}
    if len(sites) != 448 or len(keys) != 448 or len(hits) != 9 or not hits <= keys or RET not in hits:
        raise ValueError("Expected 448 distinct ALT sites with nine fixed hits including RET")
    if any(len(site.left) != FLANK_BP or len(site.right) != FLANK_BP for site in sites):
        raise ValueError("ALT site lacks reference flanks")
    return sites, hits


def ret_marker_covered(read):
    if not read.reference_start <= RET_SNP_POS0 < read.reference_end:
        return False
    qualities = read.query_qualities
    if qualities is None:
        return False
    for query, ref in read.get_aligned_pairs(matches_only=True):
        if ref == RET_SNP_POS0:
            return qualities[query] >= MIN_SNP_BASEQ and read.query_sequence[query] in "ACGT"
        if ref > RET_SNP_POS0:
            break
    return False


def count_site(bam, site, check_ret=False):
    depth = [0, 0]
    deletions = [0, 0]
    ret_depth = [0, 0]
    nonref = 0
    ref_len = site.end - site.start
    for read in bam.fetch(site.chrom, site.start - FLANK_BP, site.end + FLANK_BP):
        if (read.is_unmapped or read.is_secondary or read.is_supplementary
                or read.mapping_quality < MIN_MAPQ or not read.query_sequence):
            continue
        outcome, length = classify(read, site.start, site.end, site.base, site.left, site.right)
        if outcome == "counted":
            strand = int(read.is_reverse)
            depth[strand] += 1
            deletions[strand] += length == ref_len - 1
            nonref += length != ref_len
            if check_ret and ret_marker_covered(read):
                ret_depth[strand] += 1
    return (*depth, *deletions, nonref), ret_depth


def count_run(args):
    path, sites, pilot = args
    rows = []
    ret_depth = [0, 0]
    with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
        for site in sites:
            check_ret = pilot and site.key == RET
            counts, coverage = count_site(bam, site, check_ret)
            rows.append(counts)
            if check_ret:
                ret_depth = coverage
    return rows, ret_depth


def pilot_gate(runs, sites, hits, counts):
    hit_indices = [i for i, site in enumerate(sites) if site.key in hits]
    details = []
    for run, (rows, ret_depth) in zip(runs, counts, strict=True):
        qualifying_hits = sum(min(rows[i][:2]) >= MIN_STRAND_DEPTH for i in hit_indices)
        details.append({
            "run_accession": run["run_accession"],
            "sample_accession": run["sample_accession"],
            "covered_hits": qualifying_hits,
            "ret_spanning_f": ret_depth[0],
            "ret_spanning_r": ret_depth[1],
        })
    site_pass = sum(sample["covered_hits"] >= MIN_HITS for sample in details)
    ret_pass = sum(min(sample["ret_spanning_f"], sample["ret_spanning_r"]) >= MIN_STRAND_DEPTH
                   for sample in details)
    return {
        "expand": max(site_pass, ret_pass) >= MIN_PILOT_SAMPLES,
        "pilot_samples": len(details),
        "site_gate_samples": site_pass,
        "ret_gate_samples": ret_pass,
        "min_strand_depth": MIN_STRAND_DEPTH,
        "min_hits": MIN_HITS,
        "min_passing_samples": MIN_PILOT_SAMPLES,
        "ret_marker_min_baseq": MIN_SNP_BASEQ,
        "per_sample": details,
    }


def coverage_rows(sites, hits, counts):
    for i, site in enumerate(sites):
        depths = [rows[i][:2] for rows, _ in counts]
        yield (*site.key, site.gene, sum(f for f, _ in depths), sum(r for _, r in depths),
               sum(f + r > 0 for f, r in depths), sum(min(f, r) >= MIN_STRAND_DEPTH for f, r in depths),
               int(site.key in hits))


def write_output(path, write):
    with NamedTemporaryFile(mode="w", newline="", dir=path.parent, delete=False) as out:
        temporary = Path(out.name)
        try:
            write(out)
            out.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def write_tsv(path, fields, rows):
    def write(out):
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)

    write_output(path, write)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "full"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    sites, hits = load_panel()
    runs = selected(args.mode)
    pilot = args.mode == "pilot"
    jobs = [(WORK / "bam" / f"{r['run_accession']}.bam", sites, pilot) for r in runs]
    if args.workers == 1:
        counts = list(map(count_run, jobs))
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
            counts = list(pool.map(count_run, jobs))

    rows = ((run["run_accession"], *site.key, *row)
            for run, (run_counts, _) in zip(runs, counts, strict=True)
            for site, row in zip(sites, run_counts, strict=True))
    write_tsv(WORK / f"{args.mode}_counts.tsv", COUNT_FIELDS, rows)
    if pilot:
        write_tsv(RESULTS / "pilot_coverage.tsv", COVERAGE_FIELDS, coverage_rows(sites, hits, counts))
        gate = pilot_gate(runs, sites, hits, counts)
        write_output(RESULTS / "gate.json", lambda out: out.write(json.dumps(gate, indent=2) + "\n"))
        print(f"Pilot coverage gate passed: {gate['expand']}")
    print(f"Counted {len(runs)} runs at {len(sites)} ALT sites each")


if __name__ == "__main__":
    main()
