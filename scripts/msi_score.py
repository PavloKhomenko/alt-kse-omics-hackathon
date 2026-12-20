"""MSI-like score per sample from homopolymer length distributions -> results/msi_scores.tsv, results/msi_report.md

Usage: python scripts/msi_score.py

Idea from MSIsensor-pro (Jia et al. 2020): a microsatellite is unstable in a sample when its share of reads that
slipped away from the reference length is far above what the baseline samples show; the MSI score is the share of
unstable sites. MSIsensor-pro learns the baseline from normal samples. We have no normals for the tumor run, so the
baseline of each sample is the other samples of its own cohort (leave-one-out median and robust SD), and the blood
cohort, which should not be microsatellite-unstable, is the negative control for the score itself.

What broken repair looks like (literature): mismatch-repair-deficient tumors slip in the DNA itself, so the change
is on both strands and mostly, not only, deletions ("most allelic shifts are deletions", Kim et al. 2013 Cell; Blake et
al. 2001 Am J Pathol). Insertions rise too: COSMIC indel signatures ID1 (slippage on the new strand) and ID2 (on the
template strand) are both elevated in MMR-deficient tumors. The effect is documented for long runs (MSI markers are
10-25+ bases); we found no data for 4-9-base runs like ours. The machine itself misreads mostly as deletions
(error_pattern.py), so the deletion share is computed on the extra reads beyond the cohort's rate at each site
(excess_deletion_share); with the strand balance it is still weak evidence on its own.

The label of a flagged sample therefore rests first on two controls that cannot be tumor MSI:
1. the same IonXpress barcode is also flagged in the other run (different person, tissue and run) -> technical;
2. the sample is healthy blood -> technical (negative control).
Only then: deletions on both strands -> msi_like; otherwise unclear.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
COUNTS, SITE_QC, ALN_QC = RES / 'hp_length_counts.tsv', RES / 'hp_site_qc.tsv', RES / 'alignment_qc.tsv'

MIN_READS = 100        # reads at a site in a sample (both strands)
MIN_STRAND = 20        # reads per strand for the both-strand check
Z_SITE, MARGIN = 3.0, 0.02   # unstable site: robust z >= 3 and >= 2 points above the leave-one-out median
SD_FLOOR = 0.005
Z_SAMPLE = 3.0         # sample flagged when its score is >= 3 robust SD above its cohort's median score
SITE = ['chrom', 'start', 'end']


def per_strand(counts):
    """sample x site x strand: total, reference-length, shorter and longer reads."""
    c = counts.assign(ref=np.where(counts.length == counts.ref_length, counts.n, 0),
                      dele=np.where(counts.length < counts.ref_length, counts.n, 0),
                      ins=np.where(counts.length > counts.ref_length, counts.n, 0))
    return c.groupby(['sample', 'group', *SITE, 'base', 'ref_length', 'strand'], sort=True)[
        ['n', 'ref', 'dele', 'ins']].sum().reset_index()


def loo_baseline(values, groups):
    """Leave-one-out median and robust SD of `values` within each group (index-aligned Series)."""
    med, sd = pd.Series(np.nan, index=values.index), pd.Series(np.nan, index=values.index)
    for _, idx in values.groupby(groups).groups.items():
        v = values.loc[idx].to_numpy()
        for i, j in enumerate(idx):
            other = np.delete(v, i)
            other = other[~np.isnan(other)]
            if len(other) >= 5:
                m = np.median(other)
                med[j], sd[j] = m, max(1.4826 * np.median(np.abs(other - m)), SD_FLOOR)
    return med, sd


def unstable_sites(s):
    """Per sample x site: off-length share, its leave-one-out baseline within the cohort, and the unstable call."""
    both = s.groupby(['sample', 'group', *SITE, 'base', 'ref_length'])[['n', 'ref', 'dele', 'ins']].sum().reset_index()
    both = both[both.n >= MIN_READS].reset_index(drop=True)
    both['off'] = 1 - both.ref / both.n
    key = both.group + '|' + both.chrom + ':' + both.start.astype(str)
    both['base_med'], both['base_sd'] = loo_baseline(both.off, key)
    both['z'] = (both.off - both.base_med) / both.base_sd
    # both strands must move the same way
    st = s[s.n >= MIN_STRAND].assign(off=lambda x: 1 - x.ref / x.n)
    skey = st.group + '|' + st.chrom + ':' + st.start.astype(str) + '|' + st.strand
    st['base_med'], _ = loo_baseline(st.off, skey)
    st['up'] = st.off > st.base_med
    up = st.groupby(['sample', *SITE]).agg(n_strands=('up', 'size'), n_up=('up', 'sum')).reset_index()
    both = both.merge(up, on=['sample', *SITE], how='left').fillna({'n_strands': 0, 'n_up': 0})
    both['evaluable'] = both.base_med.notna()
    both['unstable'] = both.evaluable & (both.z >= Z_SITE) & (both.off - both.base_med >= MARGIN)
    both['both_strands'] = (both.n_strands == 2) & (both.n_up == 2)
    both['del_share'] = both.dele / (both.dele + both.ins).where(both.dele + both.ins > 0)
    # extra deletion / insertion reads beyond the machine: the cohort's leave-one-out median rate at the same site
    # (the machine itself misreads mostly as deletions, error_pattern.py, so raw shares cannot show MSI)
    for col, rate in [('dele', 'd_med'), ('ins', 'i_med')]:
        both[rate], _ = loo_baseline(both[col] / both.n, key)
        both[f'ex_{col}'] = np.maximum(0, both[col] - both[rate] * both.n)
    return both


def score(sites):
    e = sites[sites.evaluable]
    u = e[e.unstable]
    out = e.groupby(['sample', 'group']).size().rename('sites_evaluable').to_frame()
    out['sites_unstable'] = u.groupby(['sample', 'group']).size()
    out['unstable_both_strands'] = u[u.both_strands].groupby(['sample', 'group']).size()
    out['unstable_long_AT'] = u[(u.ref_length >= 6) & u.base.isin(['A', 'T'])].groupby(['sample', 'group']).size()
    out = out.fillna(0).astype(int).reset_index()
    out['msi_score'] = 100 * out.sites_unstable / out.sites_evaluable
    dele, ins = u.groupby('sample').ex_dele.sum(), u.groupby('sample').ex_ins.sum()
    out['excess_deletion_share'] = out['sample'].map(dele / (dele + ins)).round(3)
    out['both_strand_share'] = (out.unstable_both_strands / out.sites_unstable.where(out.sites_unstable > 0)).round(3)
    stats = out.groupby('group').msi_score.agg(cohort_median='median',
                                               cohort_mad=lambda x: (x - x.median()).abs().median())
    out = out.merge(stats, left_on='group', right_index=True)
    out['score_z'] = (out.msi_score - out.cohort_median) / np.maximum(1.4826 * out.cohort_mad, 0.5)
    out['flag'] = out.score_z >= Z_SAMPLE
    out['barcode'] = out['sample'].str.extract(r'IonXpress_(\d+)', expand=False)
    flagged = out[out.flag].groupby('barcode').group.agg(set)
    out['partner_flagged'] = [b in flagged.index and bool(flagged[b] - {g}) for b, g in zip(out.barcode, out.group)]
    out['pattern'] = np.select(
        [~out.flag, out.partner_flagged, out.group == 'blood',
         (out.excess_deletion_share >= 0.75) & (out.both_strand_share >= 0.75)],
        ['', 'technical_like: same barcode also flagged in the other run',
         'technical_like: healthy blood (negative control)', 'msi_like: deletions on both strands'],
        'unclear: insertions too or one strand, no barcode partner')
    return out.sort_values(['group', 'msi_score'], ascending=[False, False])


def barcode_effect(sc):
    """Same IonXpress barcode in the tumor run and the blood run: do their scores go together?"""
    b = sc.assign(barcode=sc['sample'].str.extract(r'IonXpress_(\d+)', expand=False))
    w = b.pivot_table(index='barcode', columns='group', values='msi_score').dropna()
    r = spearmanr(w.tumor, w.blood)
    top = w.rank(ascending=False)
    return w, r.statistic, r.pvalue, top


def selfcheck():
    # leave-one-out: the outlier does not enter its own baseline
    v = pd.Series([0.02, 0.02, 0.03, 0.02, 0.03, 0.02, 0.30])
    med, sd = loo_baseline(v, pd.Series(['a'] * 7))
    assert med.iloc[-1] == 0.02 and (v.iloc[-1] - med.iloc[-1]) / sd.iloc[-1] > Z_SITE
    # a site slipping by deletion on both strands is unstable and MSI-like; a balanced site is not
    rows = []
    for k in range(8):
        for strand in '+-':
            extra = 30 if k == 7 else 0
            rows.append(('s%d' % k, 'tumor', 'chr1', 10, 16, 'A', 6, strand, 200, 190 - extra, 6 + extra, 4))
    s = pd.DataFrame(rows, columns=['sample', 'group', *SITE, 'base', 'ref_length', 'strand', 'n', 'ref', 'dele', 'ins'])
    u = unstable_sites(s)
    hit = u[u.unstable]
    assert list(hit['sample']) == ['s7'] and hit.both_strands.all() and hit.del_share.iloc[0] > 0.8


def report(sc, sites):
    w, rho, p, top = barcode_effect(sc)
    both_top = top[(top.tumor == 1) & (top.blood == 1)].index.tolist()
    fmt = lambda v: f'{v:.3g}' if isinstance(v, float) else str(v)
    tab = lambda d: '\n'.join(['| ' + ' | '.join(d.columns) + ' |', '|' + '---|' * len(d.columns)] +
                              ['| ' + ' | '.join(fmt(v) for v in r) + ' |' for r in d.itertuples(index=False)])
    cols = ['group', 'sample', 'sites_evaluable', 'sites_unstable', 'msi_score', 'score_z', 'excess_deletion_share',
            'both_strand_share', 'unstable_long_AT', 'pattern']
    L = ['# MSI-like score per sample', '',
         'Generated by `scripts/msi_score.py`. MSIsensor-pro idea on our homopolymers: a site is unstable in a sample '
         f'when its off-length share is ≥ {Z_SITE:g} robust SD and ≥ {MARGIN:.0%} above the leave-one-out median of '
         f'the same cohort (≥ {MIN_READS} reads). Score = % unstable sites. A sample is flagged at ≥ {Z_SAMPLE:g} '
         'robust SD above its cohort median score. Blood (no expected MSI) is the negative control.', '',
         '**Label of a flagged sample.** Broken repair (MSI) changes the DNA itself: both strands, mostly but not only '
         'deletions (Kim et al. 2013; Blake et al. 2001; COSMIC ID1 and ID2 are both raised in MMR-deficient tumors), '
         'shown for long runs (MSI markers 10–25+ bases). Deletion share and strand balance are therefore weak evidence. '
         'The machine itself misreads mostly as deletions (63% in the tumor run, ~75% in long A/T runs, '
         '`error_pattern_report.md`), so the share is taken over the *extra* reads only: deletion and insertion reads '
         'beyond the leave-one-out median rate of the same cohort at the same site (`excess_deletion_share`). '
         'The label rests first on two controls that cannot be tumor MSI: the same barcode flagged in the other run '
         '(different person, tissue and run), and healthy blood. Then extra reads mostly deletions on both strands → '
         '`msi_like`; otherwise `unclear`. The pooled version over all long A/T runs, with a power estimate, is '
         '`pooled_msi_report.md`.', '',
         'Caveat: MSI panels use dozens to thousands of microsatellites, mostly ≥ 10 bases. Ours are 4–9-base runs in '
         '50 cancer genes, so this is a screen for odd samples, not an MSI test.', '',
         '## Cohort summary', '',
         tab(sc.groupby('group').msi_score.describe()[['count', 'min', '50%', 'max']].round(2).reset_index()), '',
         '## Flagged samples', '', tab(sc[sc.flag][cols]) if sc.flag.any() else 'None.', '',
         '## Top 5 per cohort', '', tab(sc.groupby('group').head(5)[cols]), '',
         '## Does the noise follow the barcode?', '',
         f'{len(w)} IonXpress barcodes were used in both runs (different people, tissue and run). Spearman correlation '
         f'of their tumor and blood scores: {rho:.2f} (p = {p:.3f}). Noisiest barcode in both runs: '
         f'{", ".join(both_top) or "none"} (chance about 1 in {len(w)}).', '',
         tab(w.sort_values('tumor', ascending=False).head(6).round(2).reset_index()), '',
         '## References', '',
         '- Kim TM, Laird PW, Park PJ. The landscape of microsatellite instability in colorectal and endometrial cancer '
         'genomes. Cell 2013. https://pmc.ncbi.nlm.nih.gov/articles/PMC3871995/',
         '- Blake C et al. Deletion of polyA simple repeat sequences in MSI+ tumors. Am J Pathol 2001. '
         'https://pmc.ncbi.nlm.nih.gov/articles/PMC1891934/',
         '- COSMIC indel signatures ID1 and ID2. https://cancer.sanger.ac.uk/signatures/id/',
         '- Jia P et al. MSIsensor-pro. Genomics Proteomics Bioinformatics 2020.', '']
    return '\n'.join(L)


if __name__ == '__main__':
    selfcheck()
    counts = pd.read_csv(COUNTS, sep='\t')
    qc = pd.read_csv(SITE_QC, sep='\t', keep_default_na=False)
    counts = counts.merge(qc.loc[qc.status == 'usable', SITE], on=SITE)
    sites = unstable_sites(per_strand(counts))
    sc = score(sites)
    for c in ['msi_score', 'score_z', 'cohort_median', 'cohort_mad']:
        sc[c] = sc[c].round(3)
    sc.to_csv(RES / 'msi_scores.tsv', sep='\t', index=False)
    (RES / 'msi_report.md').write_text(report(sc, sites))
    print(report(sc, sites).split('## Cohort summary')[1])
