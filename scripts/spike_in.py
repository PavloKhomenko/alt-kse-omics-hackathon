"""In-silico spike-in: would the two-cohort rules find a real prostate cancer homopolymer mutation?
-> results/spike_in.tsv, results/spike_in_summary.tsv, results/spike_in.png, results/spike_in_report.md

Usage: python scripts/spike_in.py        (offline, ~1 min)

The mutations: every homopolymer length change seen in >= 2 patients of the public prostate cancer catalogue
(prostate_catalog_hits.tsv) at a usable panel site, e.g. APC A×6 +1 (T1556Nfs*3), PTEN A×6 +1/-1.

The test: for one sample at a time, a share f of its real reads at the site (chosen at random, per strand, from the
reads it actually has) is moved to the mutant length: length + delta. A mutant molecule is then read with the same
machine noise as the rest of that sample at that site, because the moved reads keep their own measured error.
Everything else stays real data. The sample is then judged exactly like a real one by step 1 of two_cohort_rules.py:
robust z against the other samples of its cohort (leave-one-out median and MAD), excess over that median, alt reads, strand test (Fisher,
BH q against all real tests, fold), vetoes and labels. f = 1% ... 50%, every eligible sample of each cohort.

Detected = step-1 outlier that is not vetoed to noise (somatic_candidate / germline_or_clonal in tumors,
blood_low_vaf / germline_like in blood). Not modelled: the replicate veto (a real mutation would be in the replicate
too) and "recurrent" (one patient at a time).
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from cohort_stats import MIN_READS, allele_grid, depth_table
from strand_bias_test import FDR_Q, MIN_ALT_READS, MIN_FOLD, MIN_STRAND_DEPTH, PSEUDO
from two_cohort_rules import ALT_MIN, EXCESS_MIN, SD_FLOOR, SITE, SOFT, Z_MIN, label, md_table

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
VAFS = [0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.35, 0.50]
MIN_CATALOG = 2
SEED = 7


class BH:
    """BH q of one extra p-value added to the real strand tests (the other ~40k p-values stay fixed)."""

    def __init__(self, ps):
        self.ps = np.sort(np.asarray(ps))
        m = len(self.ps) + 1
        self.m = m
        arr = self.ps * m / (np.arange(len(self.ps)) + 2)
        self.suffix = np.minimum.accumulate(arr[::-1])[::-1]

    def q(self, p):
        r = np.searchsorted(self.ps, p, side='right')
        q = p * self.m / (r + 1)
        if r < len(self.ps):
            q = min(q, self.suffix[r])
        return min(q, 1.0)


def strand_status(a_f, d_f, a_r, d_r, bh):
    if min(d_f, d_r) < MIN_STRAND_DEPTH or a_f + a_r < MIN_ALT_READS:
        return 'untestable'
    ff, fr = (a_f + PSEUDO) / (d_f + 2 * PSEUDO), (a_r + PSEUDO) / (d_r + 2 * PSEUDO)
    fold = max(ff, fr) / min(ff, fr)
    q = bh.q(fisher_exact([[a_f, d_f - a_f], [a_r, d_r - a_r]]).pvalue)
    return 'strand_biased' if q < FDR_Q and fold >= MIN_FOLD else 'balanced'


def spike(lengths, n, f, delta, rng):
    """Move a random share f of the reads (multivariate hypergeometric over length bins) by delta."""
    tot = int(n.sum())
    k = rng.binomial(tot, f)
    moved = rng.multivariate_hypergeometric(n.astype(np.int64), k)
    out = {}
    for L, c, m in zip(lengths, n, moved):
        out[L] = out.get(L, 0) + int(c - m)
        if m:
            out[L + delta] = out.get(L + delta, 0) + int(m)
    return out


def robust(af):
    med = np.median(af)
    return med, max(1.4826 * np.median(np.abs(af - med)), SD_FLOOR)


def selfcheck():
    rng = np.random.default_rng(1)
    out = spike(np.array([5, 6, 7]), np.array([10, 980, 10]), 0.5, 1, rng)
    assert sum(out.values()) == 1000 and 400 < out[7] < 620
    assert spike(np.array([6]), np.array([100]), 0.0, 1, rng) == {6: 100}
    bh = BH([0.001, 0.5, 0.9])
    assert abs(bh.q(0.001) - min(0.001 * 4 / 2, 0.001 * 4 / 1)) < 1e-12
    assert strand_status(50, 500, 52, 500, BH([0.5])) == 'balanced'
    assert strand_status(100, 500, 2, 500, BH([0.5])) == 'strand_biased'
    assert strand_status(5, 10, 5, 500, BH([0.5])) == 'untestable'


def hotspots(cat, qc):
    c = cat[cat.pure].copy()
    c['length'] = c.length.astype(int)
    h = c.groupby([*SITE, 'gene', 'base', 'ref_length', 'length']).agg(
        catalog_patients=('patient', 'nunique'), protein=('protein', lambda s: s.value_counts().index[0])).reset_index()
    h = h[h.catalog_patients >= MIN_CATALOG]
    h = h.merge(qc[[*SITE, 'status', 'flags']].rename(columns={'flags': 'site_flags'}), on=SITE)
    h['usable'] = h.status == 'usable'
    h['delta'] = h.length - h.ref_length
    h['run'] = h.base + '×' + h.ref_length.astype(str)
    return h


def main():
    selfcheck()
    counts = pd.read_csv(RES / 'hp_length_counts.tsv', sep='\t')
    filt = pd.read_csv(RES / 'hp_read_filter.tsv', sep='\t')
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t', keep_default_na=False)
    sb = pd.read_csv(RES / 'hp_strand_bias.tsv', sep='\t', usecols=['p_fisher'])
    noise = pd.read_csv(RES / 'hp_sample_noise.tsv', sep='\t', keep_default_na=False)
    aln = pd.read_csv(RES / 'alignment_qc.tsv', sep='\t', keep_default_na=False)
    cat = pd.read_csv(RES / 'prostate_catalog_hits.tsv', sep='\t')
    cmp = pd.read_csv(RES / 'hp_cohort_comparison.tsv', sep='\t')

    hs = hotspots(cat, qc)
    skipped = hs[~hs.usable]
    hs = hs[hs.usable].reset_index(drop=True)
    bh = BH(sb.p_fisher.dropna())
    noisy = set(noise[noise.noisy.astype(str) == 'True']['sample'])
    sqc = {s: bool(f) for s, f in zip(aln['sample'], aln['flags'])}
    depth = depth_table(filt)
    g = allele_grid(counts, depth)
    cnt = counts.merge(hs[SITE].drop_duplicates(), on=SITE)

    rows = []
    for hi, h in hs.iterrows():
        site = (h.chrom, h.start, h.end)
        cs = cnt[(cnt.chrom == h.chrom) & (cnt.start == h.start)]
        for grp in ['tumor', 'blood']:
            gg = g[(g.group == grp) & (g.chrom == h.chrom) & (g.start == h.start) & (g.length == h.length)]
            elig = depth[(depth.group == grp) & (depth.chrom == h.chrom) & (depth.start == h.start) &
                         (depth.dp >= MIN_READS)].set_index('sample')
            base_af = gg.set_index('sample').af.reindex(elig.index).fillna(0.0)
            for si, smp in enumerate(elig.index):
                d_f, d_r = int(elig.loc[smp, 'dp_f']), int(elig.loc[smp, 'dp_r'])
                per = {s: cs[(cs['sample'] == smp) & (cs.strand == s)] for s in '+-'}
                for vi, f in enumerate(VAFS):
                    rng = np.random.default_rng([SEED, hi, si, vi, 0 if grp == 'tumor' else 1])
                    alt = {}
                    for s in '+-':
                        x = per[s]
                        new = spike(x.length.to_numpy(), x.n.to_numpy(), f, int(h.delta), rng) if len(x) else {}
                        alt[s] = new.get(int(h.length), 0)
                    a = alt['+'] + alt['-']
                    dp = d_f + d_r
                    af = a / dp
                    af_f = alt['+'] / d_f if d_f else np.nan
                    af_r = alt['-'] / d_r if d_r else np.nan
                    med, sd = robust(base_af.drop(index=smp).to_numpy())  # leave-one-out, as two_cohort_rules
                    z, excess = (af - med) / sd, af - med
                    outlier = z >= Z_MIN and excess >= EXCESS_MIN and a >= ALT_MIN
                    st = strand_status(alt['+'], d_f, alt['-'], d_r, bh)
                    reasons = [r for r, on in [('strand_biased', st == 'strand_biased'),
                                               ('strand_untestable', st == 'untestable'),
                                               ('noisy_sample', smp in noisy), ('sample_qc', sqc.get(smp, False)),
                                               ('site_flag', bool(h.site_flags))] if on]
                    lab = label(grp, reasons, 1, af_f, af_r) if outlier else 'not_outlier'
                    conf = '' if lab in ('noise', 'not_outlier') else ('low' if set(reasons) & set(SOFT) else 'high')
                    rows.append({'group': grp, 'sample': smp, 'gene': h.gene, 'chrom': h.chrom, 'start': h.start,
                                 'run': h.run, 'delta': int(h.delta), 'protein': h.protein,
                                 'catalog_patients': int(h.catalog_patients), 'vaf_true': f, 'dp': dp,
                                 'af_obs': round(af, 4), 'af_f': round(af_f, 4), 'af_r': round(af_r, 4),
                                 'cohort_median': round(med, 4), 'z': round(z, 2), 'alt': a, 'outlier': outlier,
                                 'strand_status': st, 'label': lab, 'confidence': conf,
                                 'detected': lab not in ('noise', 'not_outlier'),
                                 'detected_high': conf == 'high'})
    t = pd.DataFrame(rows)
    t.to_csv(RES / 'spike_in.tsv', sep='\t', index=False)

    # summary per allele x cohort x vaf
    t['allele'] = t.gene + ' ' + t.run + ' ' + t.delta.map('{:+d}'.format) + ' (' + t.protein + ')'
    s = t.groupby(['group', 'allele', 'vaf_true']).agg(samples=('sample', 'size'), detected=('detected', 'mean'),
                                                       detected_high=('detected_high', 'mean'),
                                                       af_obs_median=('af_obs', 'median')).reset_index()
    s.to_csv(RES / 'spike_in_summary.tsv', sep='\t', index=False, float_format='%.3f')

    def lod(x, col, level=0.9):
        ok = x[x[col] >= level].vaf_true
        return ok.min() if len(ok) else np.nan

    lim = []
    for (grp, al), x in s.groupby(['group', 'allele']):
        r = t[(t.group == grp) & (t.allele == al)].iloc[0]
        c = cmp[(cmp.chrom == r.chrom) & (cmp.start == r.start) & (cmp.delta == r.delta)]
        lim.append({'cohort': grp, 'allele': al, 'catalog_patients': r.catalog_patients,
                    'cohort_median_af': c[f'{grp}_median'].iloc[0] if len(c) else np.nan,
                    'calculated_limit': c[f'{grp}_detection_limit'].iloc[0] if len(c) else np.nan,
                    'found_in_50%_at': lod(x, 'detected', 0.5), 'found_in_90%_at': lod(x, 'detected', 0.9),
                    'high_conf_90%_at': lod(x, 'detected_high', 0.9)})
    lim = pd.DataFrame(lim).sort_values(['cohort', 'catalog_patients'], ascending=[False, False])
    overall = t.groupby(['group', 'vaf_true']).agg(detected=('detected', 'mean'),
                                                   high_conf=('detected_high', 'mean')).reset_index()
    overall_w = overall.pivot(index='vaf_true', columns='group', values=['detected', 'high_conf'])
    overall_w.columns = [f'{b} {a}' for a, b in overall_w.columns]
    overall_w = (100 * overall_w).round(0).astype(int).astype(str).add('%').reset_index()
    overall_w['vaf_true'] = (100 * overall_w.vaf_true).map('{:g}%'.format)
    germ = t[(t.vaf_true == 0.5) & t.detected]
    germ_ok = germ.label.isin(['germline_or_clonal', 'germline_like']).mean()
    why = t[(t.vaf_true >= 0.10) & ~t.detected].assign(
        why=lambda d: np.where(~d.outlier, 'not an outlier', 'vetoed: ' + d.strand_status))
    why_tab = why.groupby(['group', 'why']).size().rename('trials').reset_index()
    why_s = why.groupby(['group', 'sample']).size().sort_values(ascending=False).head(5).rename('missed').reset_index()

    # figure
    alleles = list(lim[lim.cohort == 'tumor'].allele)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    for ax, grp in zip(axes, ['tumor', 'blood']):
        for al in alleles:
            x = s[(s.group == grp) & (s.allele == al)]
            ax.plot(100 * x.vaf_true, 100 * x.detected, marker='o', ms=3, label=al)
        o = overall[overall.group == grp]
        ax.plot(100 * o.vaf_true, 100 * o.detected, color='black', lw=3, label='all alleles')
        ax.plot(100 * o.vaf_true, 100 * o.high_conf, color='black', lw=2, ls='--', label='all, high confidence')
        ax.set_xscale('log')
        ax.set_xticks([1, 2, 5, 10, 20, 50])
        ax.set_xticklabels(['1', '2', '5', '10', '20', '50'])
        ax.set_xlabel('planted mutation, % of reads')
        ax.set_title(f'{grp} cohort ({t[t.group == grp]["sample"].nunique()} samples)')
        ax.grid(alpha=.3)
    axes[0].set_ylabel('% of samples where the rules find it')
    axes[1].legend(fontsize=7, loc='lower right')
    fig.suptitle('Spike-in: known prostate cancer homopolymer mutations planted into our real reads')
    fig.tight_layout()
    fig.savefig(RES / 'spike_in.png', dpi=130)

    L = ['# Spike-in: would we find a real prostate cancer homopolymer mutation?', '',
         'Generated by `scripts/spike_in.py`. Each known prostate cancer homopolymer length change (≥ '
         f'{MIN_CATALOG} patients in the public catalogue, usable panel site) is planted into one real sample at a '
         'time: a random share of its real reads at the site, per strand, is moved to the mutant length, so the '
         'mutant reads keep the machine noise of that sample. The sample is then judged by step 1 of '
         '`two_cohort_rules.py` unchanged (robust z, excess, alt reads, strand test, vetoes, labels). '
         f'{len(t)} trials: {hs.shape[0]} alleles × every eligible sample × {len(VAFS)} levels.', '',
         '![spike-in](spike_in.png)', '',
         '## Found, all alleles together', '', md_table(overall_w), '',
         f'At 50% (one inherited copy) the found mutations are labelled germline_or_clonal / germline_like in '
         f'{germ_ok:.0%} of trials.', '',
         '## Per allele: from which planted level is it found?', '',
         'calculated_limit = the detection limit two_cohort_rules.py computes from the cohort spread (observed '
         'fraction). The found_in columns are the lowest planted level found in 50% / 90% of samples.', '',
         md_table(lim), '',
         '## Missed at ≥ 10%: why', '', md_table(why_tab), '',
         'Samples that miss most often:', '', md_table(why_s), '']
    if len(skipped):
        L += ['## Catalogue alleles not tested (site not usable)', '',
              md_table(skipped[['gene', 'run', 'delta', 'protein', 'catalog_patients', 'status']]), '']
    (RES / 'spike_in_report.md').write_text('\n'.join(L))
    print('\n'.join(L[7:]))


if __name__ == '__main__':
    main()
