"""Strand-bias test for every homopolymer length variant -> results/hp_strand_bias.tsv, hp_strand_bias_cohort.tsv,
strand_bias_report.md

Usage: python scripts/strand_bias_test.py

For each sample x homopolymer x observed non-reference length, compares the share of reads with that length on the
forward strand with the share on the reverse strand (2x2 Fisher: alt / other reads x strand). Comparing per-strand
fractions, not "is the variant 50/50", keeps the test fair where coverage itself is one-sided (STK11, FGFR3): a real
variant there follows the coverage split and stays balanced.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
COUNTS = RES / 'hp_length_counts.tsv'
HOMOPOLYMERS = RES / 'warmup_homopolymers.tsv'
QC = RES / 'alignment_qc.tsv'

MIN_STRAND_DEPTH = 20  # counted reads needed on EACH strand at the homopolymer
MIN_ALT_READS = 5      # reads with the alt length, both strands together
FDR_Q = 0.01           # Benjamini-Hochberg over all tested rows
MIN_FOLD = 3.0         # per-strand alt fractions must differ at least this much
PSEUDO = 0.5           # pseudo-count for the fold, so a zero on one strand gives a finite ratio

HP_KEY = ['chrom', 'start', 'end']


def strand_table(counts):
    """Long length counts -> one row per sample x homopolymer x alt length with per-strand depth and alt reads."""
    key = ['sample', 'group', *HP_KEY, 'base', 'ref_length']
    depth = counts.pivot_table(index=key, columns='strand', values='n', aggfunc='sum', fill_value=0)
    depth = depth.reindex(columns=['+', '-'], fill_value=0).rename(columns={'+': 'depth_fwd', '-': 'depth_rev'})
    alt = counts[counts.length != counts.ref_length]
    alt = alt.pivot_table(index=[*key, 'length'], columns='strand', values='n', aggfunc='sum', fill_value=0)
    alt = alt.reindex(columns=['+', '-'], fill_value=0).rename(columns={'+': 'alt_fwd', '-': 'alt_rev'})
    t = alt.reset_index().rename(columns={'length': 'alt_length'}).merge(depth.reset_index(), on=key)
    t.columns.name = None
    t.insert(t.columns.get_loc('alt_length') + 1, 'delta', t.alt_length - t.ref_length)
    return t


def test_rows(t):
    """Add fractions, Fisher p, BH q, fold and status to a strand table (in place, returns it)."""
    dep = t.depth_fwd + t.depth_rev
    alt = t.alt_fwd + t.alt_rev
    t['cov_fwd_frac'] = (t.depth_fwd / dep).round(4)
    t['alt_fwd_frac'] = (t.alt_fwd / alt).round(4)
    t['vaf'] = (alt / dep).round(4)
    t['vaf_fwd'] = (t.alt_fwd / t.depth_fwd.where(t.depth_fwd > 0)).round(4)
    t['vaf_rev'] = (t.alt_rev / t.depth_rev.where(t.depth_rev > 0)).round(4)
    ff = (t.alt_fwd + PSEUDO) / (t.depth_fwd + 2 * PSEUDO)
    fr = (t.alt_rev + PSEUDO) / (t.depth_rev + 2 * PSEUDO)
    t['sb_fold'] = (np.maximum(ff, fr) / np.minimum(ff, fr)).round(3)
    t['sb_strand'] = np.where(ff >= fr, '+', '-')

    testable = (t[['depth_fwd', 'depth_rev']].min(axis=1) >= MIN_STRAND_DEPTH) & (alt >= MIN_ALT_READS)
    p = pd.Series(np.nan, index=t.index)
    for i in t.index[testable]:
        r = t.loc[i]
        tab = [[r.alt_fwd, r.depth_fwd - r.alt_fwd], [r.alt_rev, r.depth_rev - r.alt_rev]]
        p[i] = fisher_exact(tab).pvalue
    q = pd.Series(np.nan, index=t.index)
    if testable.any():
        q[testable] = false_discovery_control(p[testable].to_numpy(), method='bh')
    t['p_fisher'], t['q_fisher'] = p, q
    biased = testable & (q < FDR_Q) & (t.sb_fold >= MIN_FOLD)
    t['status'] = np.select([~testable, biased], ['untestable', 'strand_biased'], 'balanced')
    return t


def selfcheck():
    rows = [  # name, depth_fwd, depth_rev, alt_fwd, alt_rev, expected status, expected strand
        ('het, one-sided coverage', 20, 980, 10, 490, 'balanced', None),
        ('het, even coverage', 500, 500, 245, 255, 'balanced', None),
        ('forward-only noise', 500, 500, 100, 5, 'strand_biased', '+'),
        ('reverse-only noise', 800, 800, 2, 60, 'strand_biased', '-'),
        ('too few reverse reads', 990, 10, 100, 1, 'untestable', None),
        ('too few alt reads', 500, 500, 3, 0, 'untestable', None),
        ('mild, significant but < 3-fold', 3000, 3000, 300, 200, 'balanced', None),
    ]
    t = pd.DataFrame([r[1:5] for r in rows], columns=['depth_fwd', 'depth_rev', 'alt_fwd', 'alt_rev'])
    t = test_rows(t)
    for (name, *_, want, strand), got, s in zip(rows, t.status, t.sb_strand):
        assert got == want, (name, got, want)
        assert strand is None or s == strand, (name, s, strand)


def chrom_key(c):
    c = c.removeprefix('chr')
    return int(c) if c.isdigit() else {'X': 23, 'Y': 24}.get(c, 25)


def cohort(t):
    """Per homopolymer x alt length x group: how often observed, testable, biased, and in which direction."""
    g = t.groupby([*HP_KEY, 'base', 'ref_length', 'gene', 'amplicon', 'crosses_edge', 'alt_length', 'delta', 'group'])
    tested = t[t.status != 'untestable']
    gb = t[t.status == 'strand_biased']
    out = g.agg(n_samples=('sample', 'size'), median_vaf=('vaf', 'median'), max_vaf=('vaf', 'max'),
                median_cov_fwd_frac=('cov_fwd_frac', 'median'))
    keys = list(out.index.names)
    out['n_testable'] = tested.groupby(keys).size().reindex(out.index, fill_value=0)
    out['n_biased'] = gb.groupby(keys).size().reindex(out.index, fill_value=0)
    out['n_biased_fwd'] = gb[gb.sb_strand == '+'].groupby(keys).size().reindex(out.index, fill_value=0)
    out['n_biased_rev'] = out.n_biased - out.n_biased_fwd
    out['median_sb_fold'] = tested.groupby(keys).sb_fold.median().reindex(out.index)
    out['biased_share'] = (out.n_biased / out.n_testable.where(out.n_testable > 0)).round(3)
    out = out.reset_index()
    out['median_vaf'] = out.median_vaf.round(4)
    return out


def md_table(df, floatfmt='{:.3g}'):
    cols = list(df.columns)
    fmt = lambda v: floatfmt.format(v) if isinstance(v, float) else str(v)
    lines = ['| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)]
    lines += ['| ' + ' | '.join(fmt(v) for v in row) + ' |' for row in df.itertuples(index=False)]
    return '\n'.join(lines)


def report(t, c):
    tum = t[t.group == 'tumor']
    lines = ['# Strand-bias test at homopolymers', '',
             'Generated by `scripts/strand_bias_test.py`. Unit: sample × homopolymer × observed non-reference length.',
             f'Testable = at least {MIN_STRAND_DEPTH} counted reads on each strand and at least {MIN_ALT_READS} alt reads. '
             f'Strand-biased = BH q < {FDR_Q} (Fisher, alt vs other reads × strand) and per-strand alt fractions differ '
             f'≥ {MIN_FOLD:g}-fold. The test compares the variant split with the coverage split, so one-sided '
             'amplicons are not penalised.', '', '## Status by group', '']
    s = t.groupby(['group', 'status']).size().unstack(fill_value=0)
    s['testable'] = s.get('balanced', 0) + s.get('strand_biased', 0)
    s['biased_of_testable'] = (s.get('strand_biased', 0) / s.testable).map('{:.1%}'.format)
    lines += [md_table(s.reset_index()), '']

    lines += ['## Strand bias grows with run length (tumor, testable rows)', '']
    x = tum[tum.status != 'untestable'].assign(run=tum.ref_length.clip(upper=8).astype(str).replace('8', '8+'))
    r = x.groupby('run').agg(rows=('status', 'size'), biased=('status', lambda v: (v == 'strand_biased').mean()),
                             median_vaf=('vaf', 'median'))
    r['biased'] = r.biased.map('{:.1%}'.format)
    lines += [md_table(r.reset_index()), '']

    lines += ['## Direction: which strand carries the bias (tumor, biased rows)', '']
    d = tum[tum.status == 'strand_biased']
    dd = pd.crosstab([d.base, d.delta.map(lambda v: f'{v:+d}')], d.sb_strand).reset_index()
    dd.columns = ['base', 'delta', *[f'strand {c}' for c in dd.columns[2:]]]
    lines += [md_table(dd), '']

    lines += ['## Most consistently strand-biased variants (tumor cohort)', '',
              'Systematic noise: biased in most tumors where testable, always on the same strand.', '']
    ct = c[(c.group == 'tumor') & (c.n_testable >= 10)].sort_values(['biased_share', 'n_biased'], ascending=False)
    cols = ['gene', 'chrom', 'start', 'base', 'ref_length', 'delta', 'n_testable', 'n_biased', 'n_biased_fwd',
            'n_biased_rev', 'median_vaf', 'median_sb_fold']
    lines += [md_table(ct[cols].head(15)), '']

    lines += ['## One-sided coverage does not make a variant biased', '',
              'Tumor rows at homopolymers where < 20% or > 80% of reads are forward, testable only.', '']
    o = tum[((tum.cov_fwd_frac < .2) | (tum.cov_fwd_frac > .8)) & (tum.status != 'untestable')]
    if len(o):
        oo = o.groupby(['gene', 'chrom', 'start', 'base', 'ref_length']).agg(
            rows=('status', 'size'), median_cov_fwd=('cov_fwd_frac', 'median'),
            median_alt_fwd=('alt_fwd_frac', 'median'), biased=('status', lambda v: (v == 'strand_biased').sum()))
        lines += [md_table(oo.reset_index().sort_values('rows', ascending=False).head(10)), '']
    else:
        lines += ['None testable.', '']

    lines += ['## High-fraction balanced variants: candidates for the germline / somatic step', '',
              'Tumor rows with VAF ≥ 15% that pass the strand test. Not classified here.', '']
    h = tum[(tum.status == 'balanced') & (tum.vaf >= .15)].sort_values('vaf', ascending=False)
    cols = ['sample', 'gene', 'chrom', 'start', 'base', 'ref_length', 'delta', 'vaf', 'vaf_fwd', 'vaf_rev', 'depth_fwd',
            'depth_rev', 'crosses_edge']
    lines += [f'{len(h)} rows; top 20:', '', md_table(h[cols].head(20)), '']
    return '\n'.join(lines)


if __name__ == '__main__':
    selfcheck()
    for f, step in [(COUNTS, 'count_homopolymer_lengths.py'), (HOMOPOLYMERS, 'warmup_homopolymers.py'),
                    (QC, 'alignment_qc.py')]:
        if not f.exists():
            raise SystemExit(f'{f} missing: run scripts/{step} first')
    counts = pd.read_csv(COUNTS, sep='\t')
    ann = pd.read_csv(HOMOPOLYMERS, sep='\t')[[*HP_KEY, 'gene', 'amplicon', 'dist_to_edge', 'crosses_edge']]
    qc = pd.read_csv(QC, sep='\t', keep_default_na=False)[['sample', 'flags']].rename(columns={'flags': 'qc_flags'})

    t = test_rows(strand_table(counts)).merge(ann, on=HP_KEY).merge(qc, on='sample', how='left')
    t = t.assign(_c=t.chrom.map(chrom_key)).sort_values(['sample', '_c', 'start', 'alt_length']).drop(columns='_c')
    first = ['sample', 'group', *HP_KEY, 'base', 'ref_length', 'gene', 'amplicon', 'dist_to_edge', 'crosses_edge',
             'alt_length', 'delta', 'status', 'sb_strand', 'sb_fold', 'q_fisher', 'p_fisher', 'vaf', 'vaf_fwd',
             'vaf_rev', 'alt_fwd', 'alt_rev', 'depth_fwd', 'depth_rev', 'cov_fwd_frac', 'alt_fwd_frac', 'qc_flags']
    t = t[first]
    c = cohort(t)
    c = c.assign(_c=c.chrom.map(chrom_key)).sort_values(['group', '_c', 'start', 'alt_length']).drop(columns='_c')

    t.to_csv(RES / 'hp_strand_bias.tsv', sep='\t', index=False, float_format='%.4g')
    c.to_csv(RES / 'hp_strand_bias_cohort.tsv', sep='\t', index=False, float_format='%.4g')
    (RES / 'strand_bias_report.md').write_text(report(t, c))

    print(f'hp_strand_bias.tsv: {len(t)} rows, hp_strand_bias_cohort.tsv: {len(c)} rows, strand_bias_report.md')
    print(t.groupby(['group', 'status']).size().unstack(fill_value=0).to_string())
