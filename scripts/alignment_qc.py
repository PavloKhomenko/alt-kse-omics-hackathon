"""Alignment QC for every BAM in work/bam/ -> results/alignment_qc.tsv, amplicon_depth.tsv, homopolymer_softclip.tsv

Usage: python scripts/alignment_qc.py

Reads are assigned to one amplicon by the midpoint of their alignment (overlapping amplicons would
double-count with plain region counts). Samples failing a threshold get a flag; nothing is dropped.
"""
import bisect
from multiprocessing import Pool
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parent.parent
BAMS = ROOT / 'work' / 'bam'
RES = ROOT / 'results'
PANEL = ROOT / 'BioHackathon_ALT_2026' / 'OncoPanel_Hotspot_210_Designed.bed'
HOMOPOLYMERS = RES / 'warmup_homopolymers.tsv'

# thresholds: first guess from the EDA, flag only
MIN_MAPPED, MIN_ON_TARGET = 0.90, 0.80
MIN_DEPTH, MIN_AMPLICONS_OK = 100, 0.95
MIN_MAPQ, EDGE_BP, CLIP_WINDOW = 20, 5, 5
PRIMER_VERDICT_FRAC = 0.20
WORKERS = 8


def load_amplicons():
    bed = pd.read_csv(PANEL, sep='\t', skiprows=1, header=None, usecols=[0, 1, 2, 3], names=['chrom', 'start', 'end', 'amplicon'])
    return bed.sort_values(['chrom', 'start'], ignore_index=True)


def build_index(amps):
    """chrom -> (sorted starts, rows) for bisect lookups."""
    return {c: (g.start.tolist(), list(g.itertuples(index=False))) for c, g in amps.groupby('chrom')}


def assign(index, chrom, mid):
    """Amplicon containing mid; with overlapping amplicons, the one whose centre is closest. None if off-target."""
    if chrom not in index:
        return None
    starts, rows = index[chrom]
    hits = [a for a in rows[:bisect.bisect_right(starts, mid)] if a.start <= mid < a.end]
    return min(hits, key=lambda a: abs((a.start + a.end) / 2 - mid)) if hits else None


def overhang(amp, rstart, rend):
    """How far the aligned read extends past either amplicon edge (0 if it stays inside)."""
    return max(amp.start - rstart, rend - amp.end, 0)


def clipped_near(read, lo, hi):
    """Is a soft-clip boundary of this read inside [lo, hi] on the reference?"""
    cig = read.cigartuples
    return (cig[0][0] == 4 and lo <= read.reference_start <= hi) or (cig[-1][0] == 4 and lo <= read.reference_end <= hi)


def qc_sample(path):
    amps, hp = load_amplicons(), pd.read_csv(HOMOPOLYMERS, sep='\t')
    index = build_index(amps)
    depth = dict.fromkeys(amps.amplicon, 0)
    total = mapped = assigned = over = 0
    with pysam.AlignmentFile(str(path)) as bam:
        rg = bam.header.to_dict()['RG'][0]
        for r in bam.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            total += 1
            if r.is_unmapped:
                continue
            mapped += 1
            if r.mapping_quality < MIN_MAPQ:
                continue
            a = assign(index, r.reference_name, (r.reference_start + r.reference_end) // 2)
            if a:
                assigned += 1
                depth[a.amplicon] += 1
                over += overhang(a, r.reference_start, r.reference_end) > EDGE_BP
        clip = []
        for h in hp.itertuples():
            lo, hi = h.start - CLIP_WINDOW, h.end + CLIP_WINDOW
            n = c = 0
            for r in bam.fetch(h.chrom, lo, hi):
                if r.is_secondary or r.is_supplementary or r.mapping_quality < MIN_MAPQ:
                    continue
                n += 1
                c += clipped_near(r, lo, hi)
            clip.append((rg['SM'], h.chrom, h.start, h.end, n, c))
    d = pd.Series(depth)
    row = dict(sample=rg['SM'], group=rg['DS'], reads=total, mapped_frac=mapped / total,
               on_target_frac=assigned / mapped if mapped else 0.0,
               depth_median=int(d.median()), depth_min=int(d.min()), n_amplicons_low=int((d < MIN_DEPTH).sum()),
               primer_overhang_frac=over / assigned if assigned else 0.0)
    return row, [(rg['SM'], k, v) for k, v in depth.items()], clip


def flags(r):
    f = [name for name, bad in [('mapping', r.mapped_frac < MIN_MAPPED), ('on_target', r.on_target_frac < MIN_ON_TARGET),
                                ('depth', r.n_amplicons_low > (1 - MIN_AMPLICONS_OK) * N_AMPLICONS)] if bad]
    return ','.join(f)


def selfcheck():
    amps = pd.DataFrame({'chrom': ['chr1'] * 3, 'start': [100, 180, 500], 'end': [200, 300, 600], 'amplicon': ['a', 'b', 'c']})
    idx = build_index(amps)
    assert assign(idx, 'chr1', 150).amplicon == 'a'
    assert assign(idx, 'chr1', 190).amplicon == 'a'  # in a and b: a-centre 150 is 40 away, b-centre 240 is 50
    assert assign(idx, 'chr1', 199).amplicon == 'b'  # a-centre 49 away, b-centre 41
    assert assign(idx, 'chr1', 400) is None and assign(idx, 'chr2', 150) is None
    a = amps.iloc[0]
    assert overhang(a, 100, 200) == 0 and overhang(a, 80, 200) == 20 and overhang(a, 110, 230) == 30


N_AMPLICONS = len(load_amplicons())

if __name__ == '__main__':
    selfcheck()
    bams = sorted(BAMS.glob('*.bam'))
    bams = [b for b in bams if not b.name.endswith('.tmp.bam')]
    if not bams:
        raise SystemExit(f'no BAMs in {BAMS}: run scripts/align_samples.py first')
    with Pool(WORKERS) as pool:
        out = pool.map(qc_sample, bams)
    qc = pd.DataFrame([o[0] for o in out])
    qc['flags'] = qc.apply(flags, axis=1)
    depth = pd.DataFrame([x for o in out for x in o[1]], columns=['sample', 'amplicon', 'depth'])
    clip = pd.DataFrame([x for o in out for x in o[2]], columns=['sample', 'chrom', 'start', 'end', 'n_reads', 'n_clipped'])
    RES.mkdir(exist_ok=True)
    qc.to_csv(RES / 'alignment_qc.tsv', sep='\t', index=False, float_format='%.4f')
    depth.to_csv(RES / 'amplicon_depth.tsv', sep='\t', index=False)
    clip.to_csv(RES / 'homopolymer_softclip.tsv', sep='\t', index=False)

    print(f'{len(qc)} samples ({(qc.group == "tumor").sum()} tumor, {(qc.group == "blood").sum()} blood)')
    print(qc.groupby('group')[['reads', 'mapped_frac', 'on_target_frac', 'depth_median', 'primer_overhang_frac']].median().round(3).to_string())
    flagged = qc[qc['flags'] != '']
    print(f'\nflagged: {len(flagged)}' + ('' if flagged.empty else '\n' + flagged[['sample', 'group', 'flags']].to_string(index=False)))
    med = qc.primer_overhang_frac.median()
    print(f'\nprimers: median {med:.1%} of reads overhang an amplicon edge by >{EDGE_BP} bp -> '
          + ('reads look UNTRIMMED (edge homopolymers need care)' if med > PRIMER_VERDICT_FRAC else 'reads look primer-trimmed'))
    hpc = clip.groupby(['chrom', 'start', 'end'])[['n_reads', 'n_clipped']].sum()
    hpc['clipped_frac'] = hpc.n_clipped / hpc.n_reads.where(hpc.n_reads > 0)
    print(f'\nhomopolymers with cohort clipped fraction > 5%: {(hpc.clipped_frac > 0.05).sum()} of {len(hpc)}')
    print(hpc.sort_values('clipped_frac', ascending=False).head(10).round(3).to_string())
