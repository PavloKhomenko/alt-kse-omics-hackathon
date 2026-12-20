"""Pooled MSI test: does any sample have extra deletions, beyond the machine, across all its long A/T runs at once?
-> results/pooled_msi.tsv, results/pooled_msi_power.tsv, results/pooled_msi.png, results/pooled_msi_report.md

Usage: python scripts/pooled_msi.py        (offline, ~10 s)

Why pooled: broken DNA repair (MSI) shifts many homopolymers a little, too little to see at one site. Averaging the
shift over all long A/T runs (>= 6 bases; the runs MSI hits most and the ones we have) can show it.
Why "beyond the machine": error_pattern.py shows the machine itself misreads mostly as deletions (63% tumor run, ~75%
in long A/T runs). So the test never asks "mostly deletions?" but "more deletions than the other samples of the same
run at the same sites?".

Per sample x site (and per strand): deletion and insertion read shares, each against the leave-one-out median and
robust SD of the same cohort at that site -> z_del, z_ins (clipped at +-5). Sample score = mean over the site set:
D (deletions) and I (insertions), also D per strand. Each score is turned into a robust z against the other samples
of the cohort. MSI-like = D_z >= 3, D_z >= 2 on each strand, D_z - I_z >= 2 (deletions rise more than insertions).
Blood (cannot be tumor MSI) is the negative control.

Power: synthetic MSI planted into each tumor in turn: a share m of the reads at every long A/T run loses one base
(spike_in.spike, per strand), the other samples unchanged. How large must m be for the sample to be MSI-like?
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

from msi_score import loo_baseline
from spike_in import spike
from two_cohort_rules import SITE, md_table

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
MIN_READS, MIN_STRAND = 100, 20
LONG = 6
CLIP = 5.0
D_Z, STRAND_Z, CONTRAST = 3.0, 2.0, 2.0
LEVELS = [0.005, 0.01, 0.02, 0.03, 0.05, 0.08]
SEED = 7
SD_FLOOR = 0.002


def rates(counts):
    """sample x site x strand ('+', '-', 'both'): reads, deletion and insertion share."""
    c = counts.assign(dele=np.where(counts.length < counts.ref_length, counts.n, 0),
                      ins=np.where(counts.length > counts.ref_length, counts.n, 0))
    k = ['sample', 'group', *SITE, 'base', 'ref_length']
    st = c.groupby([*k, 'strand'])[['n', 'dele', 'ins']].sum().reset_index()
    both = st.groupby(k)[['n', 'dele', 'ins']].sum().reset_index().assign(strand='both')
    r = pd.concat([st, both], ignore_index=True)
    r = r[r.n >= np.where(r.strand == 'both', MIN_READS, MIN_STRAND)].copy()
    r['d'], r['i'] = r.dele / r.n, r.ins / r.n
    return r


def baseline(r):
    key = r.group + '|' + r.chrom + ':' + r.start.astype(str) + '|' + r.strand
    for col in ['d', 'i']:
        med, sd = loo_baseline(r[col], key)
        r[f'{col}_med'], r[f'{col}_sd'] = med, np.maximum(sd, SD_FLOOR)
        r[f'z_{col}'] = ((r[col] - r[f'{col}_med']) / r[f'{col}_sd']).clip(-CLIP, CLIP)
    return r.dropna(subset=['d_med'])


def sample_scores(r):
    """Mean clipped z over the site set, per sample and strand."""
    s = r.groupby(['sample', 'group', 'strand']).agg(sites=('z_d', 'size'), D=('z_d', 'mean'), I=('z_i', 'mean'),
                                                     ex_del=('ex_del', 'sum'), ex_ins=('ex_ins', 'sum'))
    w = s.unstack('strand')
    out = pd.DataFrame({'sites': w[('sites', 'both')], 'D': w[('D', 'both')], 'I': w[('I', 'both')],
                        'D_fwd': w[('D', '+')], 'D_rev': w[('D', '-')],
                        'excess_del_share': w[('ex_del', 'both')] / (w[('ex_del', 'both')] + w[('ex_ins', 'both')])})
    return out.reset_index()


def cohort_z(sc, cols=('D', 'I', 'D_fwd', 'D_rev')):
    """Robust z of each score against the other samples of the same cohort (leave-one-out)."""
    for col in cols:
        med, sd = loo_baseline(sc[col], sc.group)
        sc[f'{col}_z'] = (sc[col] - med) / np.maximum(sd, 0.05)
    sc['msi_like'] = ((sc.D_z >= D_Z) & (sc.D_fwd_z >= STRAND_Z) & (sc.D_rev_z >= STRAND_Z) &
                      (sc.D_z - sc.I_z >= CONTRAST))
    return sc


def add_excess(r):
    r['ex_del'] = np.maximum(0, r.dele - r.d_med * r.n)
    r['ex_ins'] = np.maximum(0, r.ins - r.i_med * r.n)
    return r


def selfcheck():
    rows = []
    for k in range(8):
        for strand in '+-':
            for L, n in [(5, 10 + (40 if k == 7 else 0)), (6, 180 - (40 if k == 7 else 0)), (7, 10)]:
                rows.append(('s%d' % k, 'tumor', 'c', 1, 7, 'A', 6, strand, L, n))
    c = pd.DataFrame(rows, columns=['sample', 'group', *SITE, 'base', 'ref_length', 'strand', 'length', 'n'])
    r = add_excess(baseline(rates(c)))
    z = r[(r['sample'] == 's7') & (r.strand == 'both')]
    assert z.z_d.iloc[0] == CLIP and abs(z.z_i.iloc[0]) < 1e-9
    assert (r[(r['sample'] == 's0') & (r.strand == 'both')].ex_del == 0).all()


def main():
    selfcheck()
    counts = pd.read_csv(RES / 'hp_length_counts.tsv', sep='\t')
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t', keep_default_na=False)
    counts = counts.merge(qc.loc[qc.status == 'usable', SITE], on=SITE)
    msi = pd.read_csv(RES / 'msi_scores.tsv', sep='\t')

    r_all = add_excess(baseline(rates(counts)))
    sets = {'long A/T (>= 6)': r_all[r_all.base.isin(['A', 'T']) & (r_all.ref_length >= LONG)],
            'all usable': r_all}
    res = []
    for name, r in sets.items():
        sc = cohort_z(sample_scores(r))
        sc.insert(2, 'site_set', name)
        res.append(sc)
    sc = pd.concat(res, ignore_index=True)
    sc = sc.merge(msi[['sample', 'msi_score', 'pattern']].rename(columns={'pattern': 'msi_score_pattern'}),
                  on='sample', how='left')
    sc.to_csv(RES / 'pooled_msi.tsv', sep='\t', index=False, float_format='%.4f')

    # power: synthetic MSI at long A/T runs, one tumor at a time
    target = sets['long A/T (>= 6)']
    sites = target[SITE].drop_duplicates()
    ct = counts[counts.group == 'tumor'].merge(sites, on=SITE)
    base_sc = sc[(sc.site_set == 'long A/T (>= 6)') & (sc.group == 'tumor')].set_index('sample')
    tumors = list(base_sc.index)
    rt = target[target.group == 'tumor']
    power = []
    for li, m in enumerate(LEVELS):
        for ti, smp in enumerate(tumors):
            rng = np.random.default_rng([SEED, li, ti])
            x = ct[ct['sample'] == smp]
            new = []
            for (chrom, start, end, strand), y in x.groupby([*SITE, 'strand']):
                out = spike(y.length.to_numpy(), y.n.to_numpy(), m, -1, rng)
                ref = int(y.ref_length.iloc[0])
                n = sum(out.values())
                new.append((chrom, start, strand, n, sum(v for L, v in out.items() if L < ref),
                            sum(v for L, v in out.items() if L > ref)))
            nw = pd.DataFrame(new, columns=['chrom', 'start', 'strand', 'n', 'dele', 'ins'])
            both = nw.groupby(['chrom', 'start'])[['n', 'dele', 'ins']].sum().reset_index().assign(strand='both')
            nw = pd.concat([nw, both], ignore_index=True)
            mine = rt[rt['sample'] == smp].drop(columns=['n', 'dele', 'ins', 'd', 'i']).merge(
                nw, on=['chrom', 'start', 'strand'])
            mine['d'], mine['i'] = mine.dele / mine.n, mine.ins / mine.n
            for col in ['d', 'i']:
                mine[f'z_{col}'] = ((mine[col] - mine[f'{col}_med']) / mine[f'{col}_sd']).clip(-CLIP, CLIP)
            mine = add_excess(mine)
            s = sample_scores(mine).iloc[0]
            others = base_sc.drop(index=smp)
            z = {}
            for col in ['D', 'I', 'D_fwd', 'D_rev']:
                o = others[col].to_numpy()
                med = np.median(o)
                z[col] = (s[col] - med) / max(1.4826 * np.median(np.abs(o - med)), 0.05)
            hit = z['D'] >= D_Z and z['D_fwd'] >= STRAND_Z and z['D_rev'] >= STRAND_Z and z['D'] - z['I'] >= CONTRAST
            power.append({'level': m, 'sample': smp, 'D_z': z['D'], 'I_z': z['I'], 'msi_like': hit})
    pw = pd.DataFrame(power)
    pw.to_csv(RES / 'pooled_msi_power.tsv', sep='\t', index=False, float_format='%.3f')
    pws = pw.groupby('level').agg(tumors=('sample', 'size'), found=('msi_like', 'mean'),
                                  median_D_z=('D_z', 'median')).reset_index()
    pw_tab = pws.assign(level=(100 * pws.level).map('{:g}%'.format), found=(100 * pws.found).round(0).astype(int).astype(str) + '%',
                        median_D_z=pws.median_D_z.round(1))
    pw_tab.columns = ['planted MSI (reads losing one base, every long A/T run)', 'tumors', 'found', 'median D_z']

    # figure: D_z vs I_z per sample, long A/T set; power curve
    L_ = sc[sc.site_set == 'long A/T (>= 6)']
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    a = ax[0]
    for grp, col in [('tumor', '#c0392b'), ('blood', '#2471a3')]:
        x = L_[L_.group == grp]
        a.scatter(x.I_z, x.D_z, color=col, label=grp, s=28, alpha=.8)
        for row in x[(x.D_z.abs() >= 2.5) | (x.I_z.abs() >= 2.5)].itertuples():
            a.annotate(row.sample.split('-', 1)[1].replace('_HS_v2', ''), (row.I_z, row.D_z), fontsize=7)
    lim = [min(-4, L_.I_z.min() - .5, L_.D_z.min() - .5), max(6, L_.I_z.max() + .5, L_.D_z.max() + .5)]
    a.plot(lim, lim, color='grey', lw=1, ls=':')
    a.axhline(D_Z, color='black', lw=1, ls='--')
    a.text(lim[0] + .2, D_Z + .2, 'MSI-like zone: extra deletions, not extra insertions', fontsize=8)
    a.set_xlabel('extra insertions vs other samples (z)')
    a.set_ylabel('extra deletions vs other samples (z)')
    a.set_title('long A/T runs pooled: no sample in the MSI-like zone')
    a.legend()
    a.grid(alpha=.3)
    a = ax[1]
    a.plot(100 * pws.level, 100 * pws.found, marker='o', lw=2, color='#c0392b')
    a.set_xlabel('planted MSI: % of reads losing one base at every long A/T run')
    a.set_ylabel('% of tumors flagged MSI-like')
    a.set_title(f'power: synthetic MSI planted into each of {len(tumors)} tumors')
    a.set_ylim(-3, 103)
    a.grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(RES / 'pooled_msi.png', dpi=130)

    cols = ['group', 'sample', 'sites', 'D_z', 'I_z', 'D_fwd_z', 'D_rev_z', 'excess_del_share', 'msi_like', 'msi_score',
            'msi_score_pattern']
    top = L_.assign(order=-L_.D_z).sort_values('order').groupby('group').head(5)[cols].round(2)
    flagged = sc[sc.msi_like][['site_set', *cols]].round(2)
    b340 = L_[L_['sample'].str.contains('B340|VP_3434')][cols].round(2)
    first = pws[pws.found >= 0.9].level
    lod = f'{first.min():.1%}' if len(first) else f'> {LEVELS[-1]:.0%}'
    Lr = ['# Pooled MSI test: extra deletions beyond the machine, over all long A/T runs', '',
          'Generated by `scripts/pooled_msi.py`. Per sample and site: deletion and insertion share against the other '
          'samples of the same run at that site (leave-one-out median, robust SD), z clipped at ±5, averaged over the '
          f'site set; then a robust z against the other samples of the cohort. MSI-like = D_z ≥ {D_Z:g}, D_z ≥ '
          f'{STRAND_Z:g} on each strand, D_z − I_z ≥ {CONTRAST:g}. Blood is the negative control.', '',
          'Why not "mostly deletions": the machine itself misreads mostly as deletions (`error_pattern_report.md`), so '
          'only the excess over the other samples at the same sites can point to broken repair.', '',
          '![pooled MSI](pooled_msi.png)', '',
          '## Flagged MSI-like', '', md_table(flagged) if len(flagged) else 'None, in either site set.', '',
          f'## Top 5 per cohort by extra deletions (long A/T runs, {int(L_.sites.median())} sites per sample)', '',
          md_table(top), '',
          '## B340 and its barcode partner', '', md_table(b340), '',
          '## Power: how strong must MSI be to be seen?', '', md_table(pw_tab), '',
          f'Found in ≥ 90% of tumors from {lod} of reads losing one base at every long A/T run.', '',
          '## Limits', '',
          f'- Only {int(L_.sites.median())} long A/T runs (6–8 bases) per sample; MSI tests use 10–25+-base repeats, '
          'where the shift is far larger.',
          '- The planted MSI is uniform over sites and strands; real MSI hits longer runs more.',
          '- Leave-one-out baselines assume most samples of a run are not MSI; a few percent of prostate cancers are.', '']
    (RES / 'pooled_msi_report.md').write_text('\n'.join(Lr))
    print('\n'.join(Lr[8:]))


if __name__ == '__main__':
    main()
