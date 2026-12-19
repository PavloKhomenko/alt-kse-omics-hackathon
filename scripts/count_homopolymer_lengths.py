"""Observed homopolymer length in every read -> results/hp_length_counts.tsv, results/hp_read_filter.tsv

Usage: python scripts/count_homopolymer_lengths.py [sample ...]

Length = read bases strictly between the anchors (reference start-1 and end), so it does not depend on where the
aligner put the indel inside the run. Each eligible read gets one outcome: clipped, not_spanning, flank, impure or
counted. With sample stems given, only those BAMs are processed and nothing is written (timing/debug run).
"""
import itertools
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import pandas as pd
import pysam

from alignment_qc import clipped_near

ROOT = Path(__file__).resolve().parent.parent
BAMS = ROOT / 'work' / 'bam'
RES = ROOT / 'results'
FASTA = ROOT / 'BioHackathon_ALT_2026' / 'hg19.fasta'
HOMOPOLYMERS = RES / 'warmup_homopolymers.tsv'

MIN_MAPQ, FLANK_BP, CLIP_WINDOW = 20, 3, 5
WORKERS = 8
REASONS = ['clipped', 'not_spanning', 'flank', 'impure']


def classify(r, start, end, base, left, right):
    """(outcome, length) for one read at a run [start, end); left/right = reference flank bases."""
    if clipped_near(r, start - CLIP_WINDOW, end + CLIP_WINDOW):
        return 'clipped', None
    if r.reference_start > start - FLANK_BP or r.reference_end < end + FLANK_BP:
        return 'not_spanning', None
    q = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
    seq = r.query_sequence
    for pos, ref in zip([*range(start - FLANK_BP, start), *range(end, end + FLANK_BP)], left + right):
        if pos not in q or seq[q[pos]] != ref:
            return 'flank', None
    lq, rq = [q[p] for p in range(start - FLANK_BP, start)], [q[p] for p in range(end, end + FLANK_BP)]
    if lq != list(range(lq[0], lq[0] + FLANK_BP)) or rq != list(range(rq[0], rq[0] + FLANK_BP)):
        return 'flank', None
    run = seq[q[start - 1] + 1:q[end]]
    if run.strip(base):
        return 'impure', None
    return 'counted', len(run)


def count_sample(path):
    hp = pd.read_csv(HOMOPOLYMERS, sep='\t')
    lengths, outcomes = Counter(), Counter()
    with pysam.AlignmentFile(str(path)) as bam, pysam.FastaFile(str(FASTA)) as fa:
        rg = bam.header.to_dict()['RG'][0]
        for h in hp.itertuples():
            left = fa.fetch(h.chrom, h.start - FLANK_BP, h.start).upper()
            right = fa.fetch(h.chrom, h.end, h.end + FLANK_BP).upper()
            for r in bam.fetch(h.chrom, h.start - FLANK_BP, h.end + FLANK_BP):
                if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < MIN_MAPQ:
                    continue
                strand = '-' if r.is_reverse else '+'
                outcome, n = classify(r, h.start, h.end, h.base, left, right)
                outcomes[h.chrom, h.start, h.end, strand, outcome] += 1
                if n is not None:
                    lengths[h.chrom, h.start, h.end, strand, n] += 1
    return rg['SM'], rg['DS'], lengths, outcomes


def selfcheck():
    ref = 'GTCAGTCG' + 'A' * 7 + 'CTGACGTA' + 'GG'  # run [8, 15)
    hdr = pysam.AlignmentHeader.from_dict({'SQ': [{'SN': 'chrT', 'LN': 100}]})

    def read(seq, cigar, pos=0):
        r = pysam.AlignedSegment(hdr)
        r.query_name, r.query_sequence, r.reference_id, r.reference_start, r.cigarstring = 'r', seq, 0, pos, cigar
        return r

    L = len(ref)
    cases = [
        (read(ref, f'{L}M'), ('counted', 7)),
        (read(ref[:8] + ref[9:], f'8M1D{L - 9}M'), ('counted', 6)),  # deletion at run start
        (read(ref[:14] + ref[15:], f'14M1D{L - 15}M'), ('counted', 6)),  # deletion at run end
        (read(ref[:15] + 'A' + ref[15:], f'15M1I{L - 15}M'), ('counted', 8)),
        (read(ref[:8] + ref[15:], f'8M7D{L - 15}M'), ('counted', 0)),  # whole-run deletion
        (read(ref[:17] + 'T' + ref[17:], f'17M1I{L - 17}M'), ('flank', None)),
        (read(ref[:6] + 'A' + ref[7:], f'{L}M'), ('flank', None)),  # mismatch in flank
        (read(ref[:11] + 'C' + ref[12:], f'{L}M'), ('impure', None)),
        (read(ref, f'17S{L - 17}M', pos=17), ('clipped', None)),
        (read(ref[:16], '16M'), ('not_spanning', None)),
    ]
    for i, (r, want) in enumerate(cases):
        got = classify(r, 8, 15, 'A', ref[5:8], ref[15:18])
        assert got == want, (i, got, want)


def chrom_key(c):
    c = c.removeprefix('chr')
    return int(c) if c.isdigit() else {'X': 23, 'Y': 24}.get(c, 25)


if __name__ == '__main__':
    selfcheck()
    if not HOMOPOLYMERS.exists():
        raise SystemExit(f'{HOMOPOLYMERS} missing: run scripts/warmup_homopolymers.py first')
    bams = [b for b in sorted(BAMS.glob('*.bam')) if not b.name.endswith('.tmp.bam')]
    if not bams:
        raise SystemExit(f'no BAMs in {BAMS}: run scripts/align_samples.py first')
    only = sys.argv[1:]
    if only:
        bams = [b for b in bams if b.stem in only]
    t0 = time.time()
    with Pool(min(WORKERS, len(bams))) as pool:
        out = pool.map(count_sample, bams)
    print(f'{len(bams)} samples in {time.time() - t0:.0f} s')

    hp = pd.read_csv(HOMOPOLYMERS, sep='\t').rename(columns={'length': 'ref_length'})
    ann = hp[['chrom', 'start', 'end', 'base', 'ref_length', 'gene', 'amplicon', 'dist_to_edge', 'crosses_edge']]
    counts = pd.DataFrame([(s, g, *k, n) for s, g, ln, _ in out for k, n in ln.items()],
                          columns=['sample', 'group', 'chrom', 'start', 'end', 'strand', 'length', 'n'])
    counts = counts.merge(ann[['chrom', 'start', 'end', 'base', 'ref_length']], on=['chrom', 'start', 'end'])
    counts = counts[['sample', 'group', 'chrom', 'start', 'end', 'base', 'ref_length', 'strand', 'length', 'n']]

    keys = itertools.product([(s, g) for s, g, _, _ in out], ann.itertuples(index=False), '+-')
    filt = pd.DataFrame([(s, g, *a, st) for (s, g), a, st in keys],
                        columns=['sample', 'group', *ann.columns, 'strand'])
    oc = {s: o for s, _, _, o in out}
    for o in ['counted', *REASONS]:
        filt[f'n_{o}'] = [oc[r.sample][r.chrom, r.start, r.end, r.strand, o] for r in filt.itertuples()]
    filt.insert(filt.columns.get_loc('n_counted'), 'n_eligible', filt[[f'n_{o}' for o in ['counted', *REASONS]]].sum(axis=1))

    def order(df, extra):
        return df.assign(_c=df.chrom.map(chrom_key)).sort_values(['sample', '_c', 'start', 'strand', *extra]).drop(columns='_c')

    counts, filt = order(counts, ['length']), order(filt, [])
    if only:
        print(filt.drop(columns=['sample', 'group']).sum(numeric_only=True)[[c for c in filt if c.startswith('n_')]].to_string())
        raise SystemExit
    counts.to_csv(RES / 'hp_length_counts.tsv', sep='\t', index=False)
    filt.to_csv(RES / 'hp_read_filter.tsv', sep='\t', index=False)

    print(f'hp_length_counts.tsv: {len(counts)} rows, hp_read_filter.tsv: {len(filt)} rows')
    tot = filt[[c for c in filt if c.startswith('n_')]].sum()
    print((tot.drop('n_eligible') / tot.n_eligible).round(4).to_string())
    g = counts.assign(ref_n=counts.n.where(counts.length == counts.ref_length, 0)).groupby(
        ['chrom', 'start', 'end', 'base', 'ref_length'])[['ref_n', 'n']].sum()
    c = (g.ref_n / g.n).rename('ref_frac')
    print('\nlowest reference-length fraction (cohort, both strands):')
    print(c.sort_values().head(10).round(3).to_string())
