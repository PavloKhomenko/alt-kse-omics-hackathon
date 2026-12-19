"""Align every sample FASTQ to hg19 -> work/bam/<stem>.bam (+ .bai, .log).

Usage: python scripts/align_samples.py [stem ...]     # no args = all samples

Sequential: ~20 s per sample (15 s of it loading the index), ~25 min for the cohort; not worth parallelising.
Restartable: a sample whose .bam and .bam.bai both exist is skipped; files only reach their final
name after sorting and indexing succeed, so a final path never holds a partial BAM.
No duplicate marking: amplicon reads share start positions by design.
"""
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'BioHackathon_ALT_2026'
INDEX = ROOT / 'work' / 'hg19.mmi'
OUT = ROOT / 'work' / 'bam'
THREADS, SORT_THREADS, SORT_MEM = 8, 2, '768M'


def samples():
    """(stem, group, fastq) for every FASTQ under tumor/ and blood/."""
    return [(fq.stem, group, fq) for group in ('tumor', 'blood') for fq in sorted((DATA / group).glob('*.fastq'))]


def align(stem, group, fq):
    bam, bai = OUT / f'{stem}.bam', OUT / f'{stem}.bam.bai'
    if bam.exists() and bai.exists():
        return 'skip', 0.0
    tmp, tmp_bai, log = OUT / f'{stem}.tmp.bam', OUT / f'{stem}.tmp.bam.bai', OUT / f'{stem}.log'
    for f in (bam, bai, tmp, tmp_bai):  # leftovers of an interrupted run
        f.unlink(missing_ok=True)
    rg = f'@RG\\tID:{stem}\\tSM:{stem}\\tDS:{group}'
    cmd = (f"set -o pipefail; minimap2 -ax sr -t {THREADS} --secondary=no -R '{rg}' '{INDEX}' '{fq}' "
           f"| samtools sort -@ {SORT_THREADS} -m {SORT_MEM} -T '{OUT / stem}.sorttmp' -o '{tmp}' - "
           f"&& samtools index '{tmp}'")
    t0 = time.time()
    try:
        with open(log, 'w') as lf:
            # own session, so an interrupt can stop minimap2 and samtools too, not just bash
            p = subprocess.Popen(['bash', '-c', cmd], stderr=lf, start_new_session=True)
            try:
                if p.wait():
                    raise subprocess.CalledProcessError(p.returncode, cmd)
            except BaseException:
                try:
                    os.killpg(p.pid, signal.SIGTERM)
                except ProcessLookupError:  # pipeline already gone
                    pass
                p.wait()
                raise
        tmp_bai.rename(bai)
        tmp.rename(bam)
    except BaseException:  # includes Ctrl-C: never leave temp files behind
        for f in (tmp, tmp_bai, bai):
            f.unlink(missing_ok=True)
        for f in OUT.glob(f'{stem}.sorttmp*'):
            f.unlink()
        raise
    return 'done', time.time() - t0


def main(only):
    missing = [p for p in (INDEX, DATA / 'hg19.fasta') if not p.exists()]
    todo = [s for s in samples() if not only or s[0] in only]
    if only and len(todo) != len(set(only)):
        missing += sorted(set(only) - {s[0] for s in todo})
    if missing:
        sys.exit('missing: ' + ', '.join(map(str, missing)) + '  (index: see README)')
    if not todo:
        sys.exit(f'no FASTQ found under {DATA}/{{tumor,blood}}')
    OUT.mkdir(parents=True, exist_ok=True)
    t_all = time.time()
    for i, (stem, group, fq) in enumerate(todo, 1):
        status, sec = align(stem, group, fq)
        print(f'[{i}/{len(todo)}] {status:4} {group:5} {stem}' + (f'  {sec:.0f}s' if status == 'done' else ''), flush=True)
    print(f'total {time.time() - t_all:.0f}s')


def interrupt(signum, frame):
    raise KeyboardInterrupt(signal.Signals(signum).name)


if __name__ == '__main__':
    signal.signal(signal.SIGINT, interrupt)   # background jobs start with SIGINT ignored
    signal.signal(signal.SIGTERM, interrupt)
    main(set(sys.argv[1:]))
