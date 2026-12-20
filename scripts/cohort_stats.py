"""Cohort homopolymer statistics -> results/hp_site_qc.tsv, hp_cohort_stats.tsv, hp_sample_alleles.tsv, homopolymer_hotspots.bed,
homopolymer_hotspots_strict.bed

Usage: python scripts/cohort_stats.py

Tumor and blood are separate batches (blood ~2x the homopolymer error), so every statistic is per group. Allele
fraction = reads at one observed length / counted reads in that sample; samples with < MIN_READS counted reads at a
site are left out of that site's statistics, and an allele absent from an eligible sample counts as 0.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
COUNTS, FILTER = RES / 'hp_length_counts.tsv', RES / 'hp_read_filter.tsv'
WARMUP, ALN_QC = RES / 'warmup_homopolymers.tsv', RES / 'alignment_qc.tsv'

MIN_READS = 100        # counted reads for a sample to count at a site
MIN_OK_SAMPLES = 0.5   # share of a group's samples that must reach MIN_READS
MIN_STRAND_FRAC = 0.10
STRAND_GAP = 0.30      # |ref_frac fwd - rev|, pooled tumor
TOO_LONG = 10
NEAR_EDGE = 5
EXCESS = 0.10
SITE = ['chrom', 'start', 'end']
GROUPS = ['tumor', 'blood']


def site_status(crosses_edge, ref_length, ok_tumor, ok_blood, minor_strand_min, strand_gap, dist_to_edge):
    """(status, reasons, flags) for one site; shares/gaps may be NaN when unmeasured."""
    reasons = [r for r, bad in [('primer_edge', crosses_edge), ('too_long', ref_length >= TOO_LONG),
                                ('low_depth', not ok_tumor >= MIN_OK_SAMPLES)] if bad]
    flags = [f for f, on in [('single_strand', minor_strand_min < MIN_STRAND_FRAC), ('strand_artifact', strand_gap > STRAND_GAP),
                             ('near_edge', not crosses_edge and dist_to_edge < NEAR_EDGE),
                             ('low_depth_blood', not ok_blood >= MIN_OK_SAMPLES)] if on]
    return ('excluded' if reasons else 'usable'), ';'.join(reasons), ';'.join(flags)


def ref_obs_anchor(base, ref_length, length, anchor):
    return f'REF={base * ref_length};OBS={base * length};ANCHOR={anchor}'


STRICT_COLS = ['chrom', 'start', 'end', 'name', 'detail', 'amplicon']


def strict_bed(b):
    """Exact layout of Homopolymer_Hotspots_Example.bed: six columns, only alleles whose length differs from the
    reference (the example lists OBS= T, TT, TTTT, TTTTT for REF=TTT but not TTT itself), ranking kept."""
    run = b.detail.str.extract(r'^REF=([ACGT]*);OBS=([ACGT]*);ANCHOR=')
    return b.loc[run[0] != run[1], STRICT_COLS]


def selfcheck():
    assert site_status(True, 4, 1.0, 1.0, 0.5, 0.0, -2) == ('excluded', 'primer_edge', '')
    assert site_status(False, 14, 1.0, 1.0, 0.02, 0.0, 20) == ('excluded', 'too_long', 'single_strand')
    assert site_status(False, 4, 0.3, 1.0, 0.5, 0.0, 30)[:2] == ('excluded', 'low_depth')
    assert site_status(False, 4, np.nan, np.nan, np.nan, np.nan, 30) == ('excluded', 'low_depth', 'low_depth_blood')
    assert site_status(False, 4, 1.0, 0.03, 0.4, 0.0, 30) == ('usable', '', 'low_depth_blood')
    assert site_status(False, 4, 1.0, 1.0, 0.4, 0.86, 30) == ('usable', '', 'strand_artifact')
    assert site_status(False, 6, 0.9, 1.0, 0.05, 0.1, 3) == ('usable', '', 'single_strand;near_edge')
    assert ref_obs_anchor('A', 7, 7, 'C') == 'REF=AAAAAAA;OBS=AAAAAAA;ANCHOR=C'
    assert ref_obs_anchor('A', 7, 6, 'C') == 'REF=AAAAAAA;OBS=AAAAAA;ANCHOR=C'
    assert ref_obs_anchor('T', 3, 4, 'A') == 'REF=TTT;OBS=TTTT;ANCHOR=A'
    assert ref_obs_anchor('T', 3, 0, 'A') == 'REF=TTT;OBS=;ANCHOR=A'
    toy = pd.DataFrame({'chrom': 'chr7', 'start': 140453131, 'end': 140453134, 'name': 'BRAF_x', 'amplicon': 'A1',
                        'detail': [ref_obs_anchor('T', 3, n, 'A') for n in (4, 3, 0, 2)], 'extra': 0.5})
    st = strict_bed(toy)
    assert list(st.columns) == STRICT_COLS
    assert list(st.detail) == ['REF=TTT;OBS=TTTT;ANCHOR=A', 'REF=TTT;OBS=;ANCHOR=A', 'REF=TTT;OBS=TT;ANCHOR=A']


def chrom_key(c):
    c = c.removeprefix('chr')
    return int(c) if c.isdigit() else {'X': 23, 'Y': 24}.get(c, 25)


def load():
    for p, script in [(COUNTS, 'count_homopolymer_lengths.py'), (FILTER, 'count_homopolymer_lengths.py'),
                      (WARMUP, 'warmup_homopolymers.py'), (ALN_QC, 'alignment_qc.py')]:
        if not p.exists():
            raise SystemExit(f'{p} missing: run scripts/{script} first')
    hp = pd.read_csv(WARMUP, sep='\t').rename(columns={'length': 'ref_length'})
    hp['anchor'] = hp.left_flank.str[-1]
    return (pd.read_csv(COUNTS, sep='\t'), pd.read_csv(FILTER, sep='\t'), hp,
            pd.read_csv(ALN_QC, sep='\t', keep_default_na=False))


def depth_table(filt):
    """sample x site: counted reads pooled and per strand (every sample, zeros included)."""
    d = filt.pivot_table(index=['sample', 'group', *SITE], columns='strand', values='n_counted').reset_index()
    d = d.rename(columns={'+': 'dp_f', '-': 'dp_r'})
    d['dp'] = d.dp_f + d.dp_r
    return d


def site_qc(counts, depth, hp):
    ok = depth.assign(ok=depth.dp >= MIN_READS).groupby(['group', *SITE]).ok.mean().unstack('group')
    pooled = depth.groupby(['group', *SITE])[['dp_f', 'dp_r']].sum()
    minor = (np.minimum(pooled.dp_f, pooled.dp_r) / (pooled.dp_f + pooled.dp_r)).unstack('group')
    t = counts[counts.group == 'tumor']
    ref = t[t.length == t.ref_length].groupby([*SITE, 'strand']).n.sum() / t.groupby([*SITE, 'strand']).n.sum()
    ref = ref.unstack('strand')
    q = hp[[*SITE, 'gene', 'amplicon', 'base', 'ref_length', 'anchor', 'dist_to_edge', 'crosses_edge']].set_index(SITE)
    q['ok_share_tumor'], q['ok_share_blood'] = ok.tumor, ok.blood
    q['minor_strand_tumor'], q['minor_strand_blood'] = minor.tumor, minor.blood
    q['ref_frac_fwd_tumor'], q['ref_frac_rev_tumor'] = ref['+'], ref['-']
    q['strand_gap'] = (q.ref_frac_fwd_tumor - q.ref_frac_rev_tumor).abs()
    res = [site_status(r.crosses_edge, r.ref_length, r.ok_share_tumor, r.ok_share_blood,
                       np.nanmin([r.minor_strand_tumor, r.minor_strand_blood]) if np.isfinite([r.minor_strand_tumor, r.minor_strand_blood]).any() else np.nan,
                       r.strand_gap, r.dist_to_edge) for r in q.itertuples()]
    q['status'], q['reasons'], q['flags'] = zip(*res)
    return q.reset_index()


def allele_grid(counts, depth, *, shared_lengths=False):
    """Every eligible sample x site x length seen in its group, with alt reads pooled and per strand (0-filled)."""
    elig = depth[depth.dp >= MIN_READS]
    # For between-cohort comparisons distinguish zero ALT at covered sites from no eligible depth.
    keys = SITE if shared_lengths else ['group', *SITE]
    lengths = counts[[*keys, 'length']].drop_duplicates()
    g = elig.merge(lengths, on=keys)
    alt = counts.pivot_table(index=['sample', *SITE, 'length'], columns='strand', values='n', aggfunc='sum', fill_value=0)
    alt = alt.rename(columns={'+': 'alt_f', '-': 'alt_r'}).reset_index()
    g = g.merge(alt, how='left').fillna({'alt_f': 0, 'alt_r': 0})
    g['alt'] = g.alt_f + g.alt_r
    g['af'] = g.alt / g.dp
    g['af_f'] = g.alt_f / g.dp_f.where(g.dp_f > 0)
    g['af_r'] = g.alt_r / g.dp_r.where(g.dp_r > 0)
    return g


def cohort_stats(grid, qc):
    k = ['group', *SITE, 'length']
    s = grid.groupby(k).agg(n_samples=('af', 'size'), af_median=('af', 'median'), af_q25=('af', lambda x: x.quantile(.25)),
                            af_q75=('af', lambda x: x.quantile(.75)), af_f_median=('af_f', 'median'), af_r_median=('af_r', 'median'))
    grid = grid.merge(s.af_median.rename('bg').reset_index(), on=k)
    s['n_above_bg'] = (grid.af - grid.bg >= EXCESS).groupby([grid[c] for c in k]).sum()
    s = s.reset_index()
    refs = grid.merge(qc[[*SITE, 'ref_length']])
    inst = (1 - refs[refs.length == refs.ref_length].set_index(['sample', 'group', *SITE]).af)
    # samples with zero reference reads have no ref row: instability 1
    inst = inst.reindex(grid[['sample', 'group', *SITE]].drop_duplicates().set_index(['sample', 'group', *SITE]).index).fillna(1.0)
    inst = inst.groupby(['group', *SITE]).median().rename('instability').reset_index()
    s = s.merge(inst, how='left').merge(qc[[*SITE, 'gene', 'base', 'ref_length', 'status']])
    return s, grid


def sample_alleles(grid, counts, depth, qc, aln):
    alt = counts[counts.length != counts.ref_length]
    alt = alt.pivot_table(index=['sample', 'group', *SITE, 'length'], columns='strand', values='n', aggfunc='sum', fill_value=0)
    alt = alt.rename(columns={'+': 'alt_f', '-': 'alt_r'}).reset_index()
    a = alt.merge(depth, on=['sample', 'group', *SITE])
    a['alt'] = a.alt_f + a.alt_r
    a['af'] = a.alt / a.dp
    a['af_f'] = a.alt_f / a.dp_f.where(a.dp_f > 0)
    a['af_r'] = a.alt_r / a.dp_r.where(a.dp_r > 0)
    bg = grid[['group', *SITE, 'length', 'bg']].drop_duplicates()
    a = a.merge(bg, how='left')
    a['excess'] = a.af - a.bg
    a = a.merge(qc[[*SITE, 'gene', 'base', 'ref_length', 'status', 'reasons', 'flags']])
    a = a.merge(aln[['sample', 'flags']].rename(columns={'flags': 'sample_flags'}))
    return a[['sample', 'group', *SITE, 'gene', 'base', 'ref_length', 'length', 'dp', 'alt', 'af', 'dp_f', 'alt_f', 'af_f',
              'dp_r', 'alt_r', 'af_r', 'bg', 'excess', 'status', 'reasons', 'flags', 'sample_flags']]


def hotspots_bed(stats, qc):
    w = stats.pivot_table(index=[*SITE, 'length'], columns='group',
                          values=['af_median', 'af_q25', 'af_q75', 'n_above_bg', 'n_samples']).reset_index()
    w.columns = [f'{a}_{b}' if b else a for a, b in w.columns]
    inst = stats.drop_duplicates(['group', *SITE]).pivot_table(index=SITE, columns='group', values='instability')
    inst = inst.rename(columns=lambda g: f'instability_{g}').reset_index()
    b = w.merge(inst, how='left').merge(qc[[*SITE, 'gene', 'amplicon', 'base', 'ref_length', 'anchor', 'status', 'reasons', 'flags']])
    b['name'] = b.gene + '_' + b.chrom + '_' + (b.start + 1).astype(str)
    b['detail'] = [ref_obs_anchor(r.base, r.ref_length, r.length, r.anchor) for r in b.itertuples()]
    b['af_iqr_tumor'] = b.af_q75_tumor - b.af_q25_tumor
    b['notes'] = (b.reasons + ';' + b['flags']).str.strip(';')
    b['_x'], b['_c'] = b.status == 'excluded', b.chrom.map(chrom_key)
    b = b.sort_values(['_x', 'instability_tumor', '_c', 'start', 'length'], ascending=[True, False, True, True, True], na_position='last')
    cols = ['chrom', 'start', 'end', 'name', 'detail', 'amplicon', 'af_median_tumor', 'af_iqr_tumor', 'n_above_bg_tumor', 'n_samples_tumor',
            'af_median_blood', 'n_above_bg_blood', 'n_samples_blood', 'instability_tumor', 'instability_blood', 'status', 'notes']
    b = b[cols].copy()
    for c in [c for c in cols if c.startswith('n_')]:
        b[c] = b[c].astype('Int64')
    return b


def write_bed(b, path):
    with open(path, 'w') as fh:
        fh.write('track name="Homopolymer_Hotspots" description="Panel homopolymers ranked by tumor instability; '
                 'one line per observed length allele" type=bedDetail\n')
        fh.write('#' + '\t'.join(b.columns) + '\n')
        b.to_csv(fh, sep='\t', index=False, header=False, float_format='%.4f')


def write_strict_bed(b, path):
    with open(path, 'w') as fh:
        fh.write('track name="Homopolymer_Hotspots" description="Panel homopolymer length alleles ranked by tumor '
                 'instability" type=bedDetail\n')
        strict_bed(b).to_csv(fh, sep='\t', index=False, header=False)


if __name__ == '__main__':
    selfcheck()
    counts, filt, hp, aln = load()
    depth = depth_table(filt)
    qc = site_qc(counts, depth, hp)
    grid = allele_grid(counts, depth)
    stats, grid = cohort_stats(grid, qc)
    alleles = sample_alleles(grid, counts, depth, qc, aln)
    bed = hotspots_bed(stats, qc)

    def order(df, before, after):
        return df.assign(_c=df.chrom.map(chrom_key)).sort_values([*before, '_c', 'start', *after]).drop(columns='_c')

    qc, stats, alleles = order(qc, [], []), order(stats, ['group'], ['length']), order(alleles, ['sample'], ['length'])
    qc.to_csv(RES / 'hp_site_qc.tsv', sep='\t', index=False, float_format='%.4f')
    stats.to_csv(RES / 'hp_cohort_stats.tsv', sep='\t', index=False, float_format='%.4f')
    alleles.to_csv(RES / 'hp_sample_alleles.tsv', sep='\t', index=False, float_format='%.4f')
    write_bed(bed, RES / 'homopolymer_hotspots.bed')
    write_strict_bed(bed, RES / 'homopolymer_hotspots_strict.bed')

    print(f'sites: {len(qc)}  usable: {(qc.status == "usable").sum()}  excluded: {(qc.status == "excluded").sum()}')
    print(qc.reasons.str.split(';').explode().replace('', np.nan).value_counts().to_string())
    print('flags among usable:')
    print(qc[qc.status == 'usable']['flags'].str.split(';').explode().replace('', np.nan).value_counts().to_string())
    print(f'\nrows: cohort_stats {len(stats)}, sample_alleles {len(alleles)}, bed {len(bed)}, strict bed {len(strict_bed(bed))}')
    top = stats[(stats.group == 'tumor') & (stats.status == 'usable')].drop_duplicates(SITE).nlargest(10, 'instability')
    print('\nmost unstable usable sites (tumor):')
    print(top[['gene', 'chrom', 'start', 'base', 'ref_length', 'instability']].round(3).to_string(index=False))
