"""Reconcile TP53 calls before making anonymous per-alignment arrays available locally."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pysam

from count_homopolymer_lengths import BAMS, FASTA, FLANK_BP, MIN_MAPQ, RES, ROOT, classify

WORK = ROOT / 'work' / 'prjeb20222'
CACHE = ROOT / 'work' / 'tp53_reads'
OUT = RES / 'tp53_reads'
START = dict(A=7579409, B=7579432, C=7579462, G5=7579419, G6=7579470)
REF = dict(A=4, B=4, C=4, G5=5, G6=6)


def contexts():
    panel = pd.read_table(RES / 'warmup_homopolymers.tsv')
    sites = {}
    with pysam.FastaFile(str(FASTA)) as fa:
        for name, pos in START.items():
            end = pos + REF[name]
            row = panel.query('chrom == "chr17" and start == @pos and end == @end')
            seq = fa.fetch('chr17', pos - FLANK_BP, end + FLANK_BP).upper()
            if (row.amplicon.tolist() != ['AMPL7171268243'] or seq[3:-3] != 'G' * REF[name]
                    or 'G' in (seq[2], seq[-3]) or (REF[name] == 4 and seq[1:-1] != 'CAGGGGCC')):
                raise ValueError((name, seq))
            sites[name] = pos, end, 'G', seq[:3], seq[-3:]
    return sites


def observe(read, sites):
    rev = read.is_reverse
    boundary = read.reference_end if rev else read.reference_start
    ops = {op for op, size in read.cigartuples}
    clip = 2 if 5 in ops else int(4 in ops)
    q = dict((r, i) for i, r in read.get_aligned_pairs(matches_only=True))
    quality = read.query_qualities
    row = dict(reverse=int(rev), boundary=boundary, clip=clip)
    for name, args in sites.items():
        start, end = args[:2]
        _, length = classify(read, *args)
        distance = score = -1
        if length is not None:
            if clip != 2:
                distance = read.query_length - q[end] if rev else q[start - 1] + 1
            if quality is not None:
                flank = [*range(start - 3, start), *range(end, end + 3)]
                score = min(quality[q[p]] for p in flank)
                if score == 255:
                    score = -1
        row[name] = -1 if length is None else length
        row['q' + name] = score
        row['d' + name] = distance
    return row


def extract(job):
    path, group, sample, sites = job
    with pysam.AlignmentFile(str(path)) as bam:
        if group != 'PRJEB20222':
            rg = bam.header.to_dict()['RG'][0]
            if (rg['SM'], rg['DS']) != (sample, group):
                raise ValueError(path)
        rows = [observe(r, sites) for r in bam.fetch('chr17', min(START.values()) - 3, START['G6'] + 9)
                if not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.mapping_quality >= MIN_MAPQ]
    columns = ['reverse', 'boundary', 'clip'] + [prefix + s for s in sites for prefix in ('', 'q', 'd')]
    df = pd.DataFrame(rows, columns=columns, dtype='int32')
    np.savez_compressed(CACHE / (sample + '.npz'), **{k: df[k].values for k in columns})
    return group, sample


def inputs():
    alt = pd.read_table(RES / 'hp_length_counts.tsv')
    manifest = pd.read_table(RES / 'prjeb20222/manifest.tsv')
    ext = pd.read_table(WORK / 'full_counts.tsv')
    samples = alt[['group', 'sample']].drop_duplicates()
    runs = manifest.query('selected == 1').run_accession.tolist()
    if (samples.groupby('group').size().to_dict() != {'tumor': 38, 'blood': 29}
            or len(runs) != 89 or len(set(runs)) != 89 or set(runs) != set(ext.run_accession)):
        raise ValueError('Unexpected sample membership')
    sites = contexts()
    jobs = [(BAMS / (s + '.bam'), g, s, sites) for g, s in samples.values]
    jobs += [(WORK / 'bam' / (s + '.bam'), 'PRJEB20222', s, sites) for s in runs]
    return jobs, alt.query('chrom == "chr17" and start in @START.values()'), ext.query('chrom == "chr17"')


def reconcile(samples, alt, ext):
    archived = {(s, p, st): dict(zip(t.length, t.n)) for (s, p, st), t in
                alt.groupby(['sample', 'start', 'strand'])}
    external = ext.set_index(['run_accession', 'start'])
    for group, sample in samples:
        with np.load(CACHE / (sample + '.npz')) as data:
            for name, pos in START.items():
                nonref = 0
                for rev, strand in enumerate('+-'):
                    x = data[name][data['reverse'] == rev]
                    x = x[x >= 0]
                    nonref += (x != REF[name]).sum()
                    if group == 'PRJEB20222':
                        row = external.loc[(sample, pos)]
                        expected = (row.dp_r, row.del_r) if rev else (row.dp_f, row.del_f)
                        got = len(x), (x == REF[name] - 1).sum()
                    else:
                        expected = archived.get((sample, pos, strand), {})
                        got = Counter(x)
                    if got != expected:
                        raise ValueError((sample, name, strand, got, expected))
                if group == 'PRJEB20222' and nonref != row.nonref:
                    raise ValueError((sample, name, 'nonref', nonref, row.nonref))


if __name__ == '__main__':
    CACHE.mkdir(parents=True, exist_ok=True)
    jobs, alt, ext = inputs()
    with ProcessPoolExecutor(4) as pool:
        samples = list(pool.map(extract, jobs))
    reconcile(samples, alt, ext)
    print('Reconciled', len(samples), 'samples/runs')
