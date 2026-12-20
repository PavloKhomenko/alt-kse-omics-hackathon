"""Align ENA reads in one minimap2 invocation per batch and split by ENA read ID."""
import argparse
import shutil
import subprocess
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from prjeb_input import ROOT, WORK, selected, verified

BAM = WORK / "bam"


def align(records):
    BAM.mkdir(exist_ok=True)
    pending = {}
    for r in records:
        run = r["run_accession"]
        fq = WORK / f"{run}.fastq.gz"
        if not verified(fq, r):
            raise ValueError(f"Missing or corrupt {fq}")
        if not all((BAM / f"{run}.{suffix}").exists() for suffix in ("bam", "bam.bai")):
            pending[run] = fq
    if not pending:
        return
    with TemporaryDirectory(dir=WORK) as tmp:
        folder = Path(tmp)
        mixed = folder / "sorted.bam"
        cmd = ["minimap2", "-ax", "sr", "-t", "8", "--secondary=no",
               str(ROOT / "work/hg19.mmi"), "-"]
        # ENA single-end names already include the run. Concatenated gzip streams
        # preserve each original name and avoid loading the hg19 index per run.
        with (WORK / "alignment.log").open("a") as log, subprocess.Popen(
                cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log) as mapper:
            with subprocess.Popen(["samtools", "sort", "-@", "2", "-m", "512M",
                                   "-o", str(mixed), "-"], stdin=mapper.stdout) as sorter:
                mapper.stdout.close()
                with mapper.stdin as pipe:
                    for fq in pending.values():
                        with fq.open("rb") as source:
                            shutil.copyfileobj(source, pipe)
                if mapper.wait() or sorter.wait():
                    raise RuntimeError("Mapping failed, see alignment.log")
        with pysam.AlignmentFile(str(mixed)) as source, ExitStack() as stack:
            streams = {run: stack.enter_context(pysam.AlignmentFile(
                str(folder / f"{run}.bam"), "wb", template=source)) for run in pending}
            seen = set()
            for read in source:
                run = read.query_name.partition(".")[0]
                streams[run].write(read)
                seen.add(run)
            if seen != set(pending):
                raise ValueError("Some runs have no records")
        for run in pending:
            path = folder / f"{run}.bam"
            pysam.index(str(path))
            for f in (path, Path(str(path) + ".bai")):
                f.replace(BAM / f.name)
            print("Aligned", run, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=["pilot", "full"])
    align(selected(parser.parse_args().scope))
