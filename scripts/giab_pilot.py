"""Opt-in indexed HG002 pilot. No remote handles are passed to htslib."""
import hashlib
import json
import struct
import time
import urllib.request
from collections import Counter
from pathlib import Path

import pysam

from count_homopolymer_lengths import FASTA, MIN_MAPQ, REASONS, classify
from giab_eval import ROOT, OUT, inventory, read, save

CACHE = ROOT / "work/giab"
BAM = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/ion_exome/HG002_NA24385_SRR1767406_IonXpress_020_rawlib_24028.bam"
PREFIX = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh37/HG002_GRCh37_1_22_v4.2.1_benchmark"
URLS = {"benchmark.bed": PREFIX + "_noinconsistent.bed", "benchmark.vcf.gz": PREFIX + ".vcf.gz",
        "benchmark.vcf.gz.tbi": PREFIX + ".vcf.gz.tbi", "run.bai": BAM + ".bai", "bam": BAM}
SIZE = 53730862860
PINNED = {
    "benchmark.bed": "e8c5926783b9b2cf0c181891a978959a8591862e444151cf55f4a073352d8115",
    "benchmark.vcf.gz": "a40525db0ecba79a7e5c28e7765b97a265f3a143fd1141c66b1f5fd7c6092e69",
    "benchmark.vcf.gz.tbi": "a67da54fc965bbb4268c649a58763ad9f641c8f3746a9faf7bbc5d10b58b630f",
    "run.bai": "c38da7a4d45ca2b24d8fa951dd35211b1ab1ccf8347ec393539edfdd097aff5f",
    "0-262144.bgzf": "d7168da522c8fab3b43e6fa19e3017c199594a0e01c9228cc04e934c92ad8383",
    "262144-2097152.bgzf": "f7bc9fdd76a626e85b1b1a178961becc5859b3bb9e3cd915f8e4edd51d1e537c",
}
MANIFEST = OUT / "run.json"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


class Transfer:
    def __init__(self, folder=CACHE, limit=2**31, seconds=1800, *, bam_url=BAM, bam_size=SIZE):
        self.bam_size = bam_size
        folder.mkdir(exist_ok=True, parents=True)
        self.folder = folder
        self.start = time.monotonic()
        self.log = dict(donor="HG002", run="SRR1767406", benchmark="GRCh37 v4.2.1",
                        urls={**URLS, "bam": bam_url, "run.bai": bam_url + ".bai"}, limit=limit, seconds=seconds, bytes=0, hits=0, status="partial")
        self.index = folder / "cache.json"
        self.meta = json.loads(self.index.read_text()) if self.index.exists() else {}
        self.pins = dict(PINNED)
        if folder == CACHE and MANIFEST.exists():
            previous = json.loads(MANIFEST.read_text())
            for name, entry in previous["resources"].items():
                if isinstance(entry, dict):
                    self.pins.setdefault(name, entry["sha256"])
        self.log["cached_bytes_at_start"] = sum(x["size"] for x in self.meta.values() if isinstance(x, dict))

    def elapsed(self):
        return time.monotonic() - self.start

    def get(self, key, begin=None, end=None):
        ranged = key == "bam"
        name = f"{begin}-{end}.bgzf" if ranged else key
        path = self.folder / name
        url = self.log["urls"][key]
        if name in self.meta and path.exists():
            record = self.meta[name]
            if (record["url"] != url or digest(path) != record["sha256"]
                    or record["sha256"] != self.pins.get(name, record["sha256"])):
                raise ValueError(f"Invalid cached resource {name}")
            self.log["hits"] += 1
            return path
        remaining = self.log["seconds"] - self.elapsed()
        if remaining <= 0:
            raise TimeoutError("Pilot deadline")
        headers = {}
        if ranged:
            if not 0 <= begin < end <= self.bam_size or end - begin > self.log["limit"] - self.log["bytes"]:
                raise ValueError("Range outside budget")
            headers["Range"] = f"bytes={begin}-{end-1}"
        request = urllib.request.Request(url, headers=headers)
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(request, timeout=min(remaining, 45)) as response:
            h = response.headers
            if ranged:
                expected = f"bytes {begin}-{end-1}/{self.bam_size}"
                if response.status != 206 or h.get("Content-Range") != expected:
                    raise ValueError("Invalid BAM range response")
                identity = h.get("ETag") or h.get("Last-Modified")
                if not identity or self.meta.setdefault("bam_identity", identity) != identity:
                    raise ValueError("BAM resource changed")
            size = int(h["Content-Length"])
            if size <= 0 or (ranged and size != end-begin) or size + self.log["bytes"] > self.log["limit"]:
                raise ValueError("Invalid size or transfer budget exhausted")
            with tmp.open("wb") as out:
                while out.tell() < size:
                    if self.elapsed() >= self.log["seconds"]:
                        raise TimeoutError("Pilot deadline")
                    block = response.read(min(262144, size-out.tell()))
                    if not block:
                        raise IOError("Truncated resource")
                    self.log["bytes"] += len(block)
                    out.write(block)
        checksum = digest(tmp)
        if self.pins.get(name, checksum) != checksum:
            raise ValueError(f"Changed resource {name}")
        tmp.replace(path)
        self.meta[name] = dict(url=url, sha256=checksum, size=size)
        write_json(self.index, self.meta)
        return path

    def snapshot(self):
        self.log.update(elapsed=round(self.elapsed(), 3), resources=self.meta)
        write_json(MANIFEST, self.log)


def prepare(t):
    if not (OUT / "folds.tsv").exists():
        raise ValueError("Freeze ALT first")
    t.log["frozen"] = {p.name: digest(p) for p in [OUT / "folds.tsv", OUT / "predictions.tsv"] if p.exists()}
    if MANIFEST.exists() and json.loads(MANIFEST.read_text())["frozen"] != t.log["frozen"]:
        raise ValueError("Frozen evaluation inputs have changed")
    t.snapshot()
    for key in ("run.bai", "benchmark.bed", "benchmark.vcf.gz", "benchmark.vcf.gz.tbi"):
        t.get(key)
        t.snapshot()

# M5 fields in https://storage.googleapis.com/gcp-public-data--broad-references/hg19/v0/Homo_sapiens_assembly19.dict
M5 = """1b22b98cdeb4a9304cb5d48026a85128 a0d9851da00400dec1098a9255ac712e
fdfd811849cc2fadebc929bb925902e5 23dccd106897542ad87d2765d28a19a1
0740173db9ffd264d728f32784845cd7 1d3a93a248d92a729ee764823acbbc6b
618366e953d6aaad97dbe4777c29375e 96f514a9929e410c6651697bded59aec
3e273117f15e0a400f01055d9f393768 988c28e000e84c26d552359af1ea2e1d
98c59049a2df285c76ffb1c6db8f8b96 51851ac0e1a115847ad36449b0015864
283f8d7892baa81b510a015719ca7b0b 98f3cae32b2a2e9524bc19813927542e
e5645a794a8238215b2cd77acb95a078 fc9b1a7b42b97a864f56b348b06095e6
351f64d4f4f9ddd45b35336ad97aa6de b15d4b2d29dde9d3e4f93d1d0f2cbc9c
1aacd71f30db8e561810913e0b72636d 0dec9660ec1efaaf33281c0d5ea2560f
2979a6085bfe28e3ad6f552f361ed74d a718acaa6135fdca8357d5bfe94211dd""".split()


def verify_reference(fa, vcf, bam):
    if list(vcf.header.samples) != ["HG002"]:
        raise ValueError("Unexpected benchmark donor")
    for i, expected in enumerate(M5, 1):
        chrom = f"chr{i}"
        size = fa.get_reference_length(chrom)
        if size != vcf.header.contigs[str(i)].length or size != bam.get_reference_length(chrom):
            raise ValueError(f"Incompatible reference {chrom}")
        checksum = hashlib.md5(usedforsecurity=False)
        for start in range(0, size, 2**22):
            checksum.update(fa.fetch(chrom, start, min(size, start+2**22)).upper().encode())
        if checksum.hexdigest() != expected:
            raise ValueError(f"Sequence mismatch {chrom}")


def benchmark_status(vcf, chrom, start, end):
    if vcf is None:
        raise ValueError("Missing benchmark")
    # Include the preceding VCF anchor for an insertion at the left boundary.
    for r in vcf.fetch(chrom.removeprefix("chr"), start-1, end):
        if r.stop <= start and not any(len(a) > len(r.ref) for a in r.alts or ()):
            continue
        gt = r.samples["HG002"].get("GT")
        if not gt or None in gt or "PASS" not in r.filter:
            return "ambiguous"
        if any(gt):
            return "variant"
    return "reference"


def screen(df, vcf):
    import numpy as np
    import pandas as pd
    bed = pd.read_csv(CACHE / "benchmark.bed", sep="\t", names=["chrom", "start", "end"])
    df["confident"] = False
    for chrom, rows in df.groupby("chrom"):
        intervals = bed.loc[bed.chrom == int(chrom.removeprefix("chr"))]
        idx = np.searchsorted(intervals.start, rows.start-3, side="right") - 1
        df.loc[rows.index, "confident"] = (idx >= 0) & (intervals.end.to_numpy()[idx] >= rows.end+3)
    df["genotype"] = [benchmark_status(vcf, r.chrom, r.start-3, r.end+3)
                      if r.confident else "outside_benchmark" for r in df.itertuples()]
    df["reason"] = np.select([df.status != "usable", df.genotype != "reference"],
                             ["alt_excluded", df.genotype], default="pending")
    return df


def load_index(path):
    """BAI linear offsets point to the first possible read for a 16 KiB window."""
    result = {}
    with path.open("rb") as f:
        def integer():
            return struct.unpack("<I", f.read(4))[0]

        if f.read(4) != b"BAI\1" or integer() != 25:
            raise ValueError("Unexpected HG002 index")
        for chrom in range(1, 26):
            chunks = []
            for _ in range(integer()):
                bin_id = integer()
                pairs = list(struct.iter_unpack("<QQ", f.read(16 * integer())))
                if bin_id < 37450:
                    chunks.extend(pairs)
            offsets = struct.unpack(f"<{(n := integer())}Q", f.read(n * 8))
            if chunks:
                result[f"chr{chrom}"] = (offsets, min(chunks)[0], max(b for _, b in chunks))
    return result


def window(index, row, bam_size=SIZE):
    offsets, first, last = index[row.chrom]
    start = (row.start-3) >> 14
    stop = ((row.end+2) >> 14) + 1
    begin = next((x for x in reversed(offsets[:start+1]) if x), first)
    end = next((x for x in offsets[stop:] if x > begin), last)
    # Only an initial size estimate. Reading must pass the target or reach chromosome end.
    return begin, min(bam_size, (end >> 16) + 131072), last


EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def make_header(t):
    path = CACHE / "header.bam"
    with path.open("wb") as out:
        for a, b in [(0, 262144), (262144, 2097152)]:
            out.write(t.get("bam", a, b).read_bytes())
        out.write(EOF)
    return path


def read_window(path, prefix, offset, last, chrom, end, folder=CACHE):
    """Rebase BAM virtual offsets onto a compact local stream of whole BGZF blocks."""
    data = path.read_bytes()
    n = 0
    while n + 18 <= len(data):
        size = struct.unpack_from("<H", data, n+16)[0] + 1
        if size < 28 or data[n:n+2] != b"\x1f\x8b":
            raise ValueError("Bad BGZF boundary")
        if n + size > len(data):
            break
        n += size
    local = folder / "window.bam"
    local.write_bytes(prefix + data[:n] + EOF)
    shift = (len(prefix) - (offset >> 16)) << 16
    records = []
    with pysam.AlignmentFile(str(local), "rb") as bam:
        bam.seek(offset + shift)
        while bam.tell() < last + shift:
            if bam.tell() >> 16 >= len(prefix) + n:
                raise IOError("Insufficient BAM range")
            r = next(bam)
            if r.reference_name != chrom:
                raise ValueError("Inconsistent BAI reference order")
            if r.reference_start >= end:
                break
            if not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.mapping_quality >= MIN_MAPQ:
                records.append(r)
    return records


def depth_reason(f, r):
    if f+r < 100:
        return "low_depth"
    return "low_strand" if min(f, r) < 25 else "eligible"


def measure(row, records, fa):
    left = fa.fetch(row.chrom, row.start-3, row.start).upper()
    right = fa.fetch(row.chrom, row.end, row.end+3).upper()
    if fa.fetch(row.chrom, row.start, row.end).upper() != row.base * row.ref_length:
        raise ValueError("ALT reference mismatch")
    counts = Counter({k: 0 for k in [*REASONS, "eligible_reads", "dp_f", "dp_r", "alt_f", "alt_r"]})
    for r in records:
        if r.reference_end <= row.start-3 or r.reference_start >= row.end+3:
            continue
        counts["eligible_reads"] += 1
        outcome, length = classify(r, row.start, row.end, row.base, left, right)
        if outcome != "counted":
            counts[outcome] += 1
        else:
            strand = "r" if r.is_reverse else "f"
            counts["dp_"+strand] += 1
            counts["alt_"+strand] += int(length != row.ref_length)
    total = counts["dp_f"] + counts["dp_r"]
    assert total + sum(counts[k] for k in REASONS) == counts["eligible_reads"]
    reason = depth_reason(counts["dp_f"], counts["dp_r"])
    value = (counts["alt_f"] + counts["alt_r"]) / total if reason == "eligible" else None
    return dict(counts, reason=reason, external=value)


def batches(df, index, bam_size=SIZE):
    selected = df.loc[df.reason == "pending"].sort_values(["ref_length", "amplicon"], ascending=[False, True])
    groups = selected.drop_duplicates("amplicon")
    groups = groups.assign(order=groups.groupby("ref_length").cumcount()).sort_values(["order", "ref_length"])
    probe = set(groups.amplicon.iloc[:10])
    spans = sorted((window(index, r, bam_size), r.Index) for r in selected.itertuples())
    merged = []
    for (offset, end, last), i in spans:
        if merged and merged[-1][2] == last and offset >> 16 <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
            merged[-1][3].append(i)
        else:
            merged.append([offset, end, last, [i]])
    first = [x for x in merged if set(df.loc[x[3], "amplicon"]) & probe]
    return probe, first, [x for x in merged if x not in first]


def pilot(t):
    prepare(t)
    header = make_header(t)
    index = load_index(CACHE / "run.bai")
    with pysam.FastaFile(str(FASTA)) as fa, pysam.VariantFile(str(CACHE / "benchmark.vcf.gz")) as vcf:
        with pysam.AlignmentFile(str(header), "rb") as bam:
            verify_reference(fa, vcf, bam)
            if list(bam.references[:22]) != [f"chr{i}" for i in range(1, 23)]:
                raise ValueError("Unexpected BAM contig order")
            short = CACHE / "short.bam"
            with pysam.AlignmentFile(str(short), "wb", reference_names=bam.references,
                                     reference_lengths=bam.lengths):
                pass
        prefix = short.read_bytes()[:-len(EOF)]
        df = screen(inventory(), vcf)
        assert df.confident.sum() == 440 and df.loc[df.status == "usable", "confident"].sum() == 414
        probe, first, rest = batches(df, index)
        t.log["reference"] = "GRCh37 autosomes M5 verified"
        df["external"] = float("nan")
        save(df, "intervals.tsv")
        for stage, windows in [("probe", first), ("panel", rest)]:
            start, used = t.elapsed(), t.log["bytes"]
            for offset, end, last, ids in windows:
                if t.elapsed() >= t.log["seconds"]:
                    raise TimeoutError("Pilot deadline")
                part = t.get("bam", offset >> 16, end)
                rows = df.loc[ids]
                records = read_window(part, prefix, offset, last, rows.chrom.iloc[0], rows.end.max()+3)
                for row in rows.itertuples():
                    for field, value in measure(row, records, fa).items():
                        df.loc[row.Index, field] = value
                save(df, "intervals.tsv")
            if stage == "probe":
                sample = df.loc[df.amplicon.isin(probe) & df.genotype.eq("reference") & df.status.eq("usable")]
                remaining = sum(b-(a >> 16) for a,b,_,_ in rest)
                t.log["probe"] = dict(amplicons=sorted(probe), sites=len(sample), eligible=int(sample.external.count()),
                                      median_depth=float((sample.dp_f+sample.dp_r).median()),
                                      bytes=t.log["bytes"]-used, seconds=round(t.elapsed()-start, 2),
                                      remaining_span_bytes=remaining,
                                      estimated_seconds=round((t.elapsed()-start)*len(rest)/len(first)))
                t.snapshot()
                print(t.log["probe"], flush=True)
        if df.reason.eq("pending").any():
            raise ValueError("Incomplete measurements")
        t.log["status"] = "complete"
        t.log["intervals_sha256"] = digest(OUT / "intervals.tsv")


if __name__ == "__main__":
    transfer = Transfer()
    try:
        pilot(transfer)
    except Exception as exc:
        transfer.log["error"] = str(exc)
        raise
    finally:
        if "resources" in transfer.log:
            transfer.snapshot()
