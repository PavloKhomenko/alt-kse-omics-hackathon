"""How does the machine misread homopolymers? Deletions vs insertions by run length, base and run
-> results/error_pattern.tsv, results/error_pattern.png, results/error_pattern_report.md

Usage: python scripts/error_pattern.py        (offline, seconds)

Per sample x usable site: share of reads one or more bases shorter (deletion) or longer (insertion) than the reference
run. Summarised per cohort (= sequencing run: tumor 368OW, blood P897M) x run length x base class (A/T, C/G): median
over sites of the median over samples. Deletion share = deletion reads / all off-length reads.

Why: broken DNA repair (MSI) also shows up as mostly deletions. If the machine's own mistakes are mostly deletions too,
"mostly deletions" cannot tell MSI from machine noise, and an MSI test has to look at the excess over the machine's
pattern instead (pooled_msi.py).
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

from two_cohort_rules import SITE, md_table

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
MIN_READS = 100
CLS = {'A': 'A/T', 'T': 'A/T', 'C': 'C/G', 'G': 'C/G'}


def per_sample_site(counts):
    c = counts.assign(dele=np.where(counts.length < counts.ref_length, counts.n, 0),
                      ins=np.where(counts.length > counts.ref_length, counts.n, 0))
    s = c.groupby(['sample', 'group', *SITE, 'base', 'ref_length'])[['n', 'dele', 'ins']].sum().reset_index()
    s = s[s.n >= MIN_READS].copy()
    s['del_rate'], s['ins_rate'] = s.dele / s.n, s.ins / s.n
    s['cls'] = s.base.map(CLS)
    return s


def summarise(s):
    site = s.groupby(['group', *SITE, 'cls', 'ref_length']).agg(
        del_rate=('del_rate', 'median'), ins_rate=('ins_rate', 'median'), dele=('dele', 'sum'),
        ins=('ins', 'sum')).reset_index()
    site['del_share'] = site.dele / (site.dele + site.ins).where(site.dele + site.ins > 0)
    out = site.groupby(['group', 'cls', 'ref_length']).agg(
        sites=('start', 'size'), del_rate=('del_rate', 'median'), ins_rate=('ins_rate', 'median'),
        del_share=('del_share', 'median')).reset_index()
    return site, out


def selfcheck():
    c = pd.DataFrame({'sample': 'a', 'group': 'tumor', 'chrom': 'c', 'start': 1, 'end': 7, 'base': 'A',
                      'ref_length': 6, 'length': [5, 6, 7], 'n': [30, 160, 10]})
    s = per_sample_site(c)
    assert s.del_rate.iloc[0] == 0.15 and s.ins_rate.iloc[0] == 0.05 and s.cls.iloc[0] == 'A/T'
    _, o = summarise(s)
    assert o.del_share.iloc[0] == 0.75


def main():
    selfcheck()
    counts = pd.read_csv(RES / 'hp_length_counts.tsv', sep='\t')
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t', keep_default_na=False)
    counts = counts.merge(qc.loc[qc.status == 'usable', SITE], on=SITE)
    s = per_sample_site(counts)
    site, out = summarise(s)
    out.to_csv(RES / 'error_pattern.tsv', sep='\t', index=False, float_format='%.4f')

    # overall deletion share per cohort, and per sample (all usable sites pooled)
    smp = s.groupby(['group', 'sample'])[['dele', 'ins']].sum()
    smp['del_share'] = smp.dele / (smp.dele + smp.ins)
    smp = smp.reset_index()
    tot = s.groupby('group')[['dele', 'ins', 'n']].sum()
    tot['del_share'] = tot.dele / (tot.dele + tot.ins)
    tot['error_rate'] = (tot.dele + tot.ins) / tot.n
    long_at = site[(site.cls == 'A/T') & (site.ref_length >= 6)].groupby('group').del_share.median()

    colors = {'A/T': '#c0392b', 'C/G': '#2471a3'}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for k, grp in enumerate(['tumor', 'blood']):
        a = ax[k]
        for cls, col in colors.items():
            x = out[(out.group == grp) & (out.cls == cls)]
            a.plot(x.ref_length, 100 * x.del_rate, color=col, marker='o', lw=2, label=f'{cls} deletions')
            a.plot(x.ref_length, 100 * x.ins_rate, color=col, marker='s', lw=2, ls='--', label=f'{cls} insertions')
        a.set_title(f'{grp} run: reads misread, median over sites')
        a.set_xlabel('homopolymer length in the reference')
        a.set_ylabel('% of reads')
        a.grid(alpha=.3)
        a.legend(fontsize=8)
    ymax = max(ax[0].get_ylim()[1], ax[1].get_ylim()[1])
    ax[0].set_ylim(0, ymax), ax[1].set_ylim(0, ymax)
    a = ax[2]
    for grp, ls in [('tumor', '-'), ('blood', ':')]:
        for cls, col in colors.items():
            x = out[(out.group == grp) & (out.cls == cls)]
            a.plot(x.ref_length, 100 * x.del_share, color=col, ls=ls, marker='o', lw=2, label=f'{grp} {cls}')
    a.axhline(50, color='grey', lw=1)
    a.set_ylim(0, 100)
    a.set_title('deletion share of misread reads')
    a.set_xlabel('homopolymer length in the reference')
    a.set_ylabel('% deletions')
    a.grid(alpha=.3)
    a.legend(fontsize=8)
    fig.suptitle('How the machine misreads homopolymers (usable sites, every sample)')
    fig.tight_layout()
    fig.savefig(RES / 'error_pattern.png', dpi=130)

    t = out.assign(del_rate=(100 * out.del_rate).round(2), ins_rate=(100 * out.ins_rate).round(2),
                   del_share=(100 * out.del_share).round(0))
    t.columns = ['cohort', 'base', 'length', 'sites', 'deletions %', 'insertions %', 'deletion share %']
    sm = smp.groupby('group').del_share.describe()[['min', '50%', 'max']].round(3).reset_index()
    L = ['# How the machine misreads homopolymers', '',
         'Generated by `scripts/error_pattern.py`. Usable sites, every sample with ≥ 100 reads; per cohort (= run) × '
         'base × reference length: median over sites of the median over samples.', '',
         '![error pattern](error_pattern.png)', '',
         '## In plain words', '',
         f'- **The machine misreads mostly as deletions.** All sites pooled, {tot.loc["tumor", "del_share"]:.0%} of '
         f'misread reads in the tumor run and {tot.loc["blood", "del_share"]:.0%} in the blood run are deletions '
         f'(error rate {tot.loc["tumor", "error_rate"]:.1%} and {tot.loc["blood", "error_rate"]:.1%}).',
         f'- **Long A/T runs (≥ 6) are the most deletion-heavy:** median deletion share '
         f'{long_at.get("tumor", np.nan):.0%} (tumor run) and {long_at.get("blood", np.nan):.0%} (blood run).',
         '- **So "mostly deletions" is the machine\'s own signature too.** It cannot show broken DNA repair. An MSI '
         'test on these data must ask whether a sample has *more* deletions than the other samples at the same sites '
         '(the excess over the machine), on both strands: `pooled_msi.py`.', '',
         '## By length and base', '', md_table(t), '',
         '## Deletion share per sample (all usable sites pooled)', '', md_table(sm), '']
    (RES / 'error_pattern_report.md').write_text('\n'.join(L))
    print('\n'.join(L[6:12]))
    print(md_table(t))


if __name__ == '__main__':
    main()
