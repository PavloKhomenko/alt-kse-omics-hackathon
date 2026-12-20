"""Noise / germline / somatic at homopolymers with tumor and blood as two separate cohorts
-> results/hp_cohort_outliers.tsv, hp_cohort_comparison.tsv, hp_sample_noise.tsv, two_cohort_report.md

Usage: python scripts/two_cohort_rules.py        (offline; needs results/prostate_catalog_hits.tsv from
                                                   scripts/fetch_prostate_catalog.py)

The two cohorts differ in everything: people (38 men with prostate cancer vs 29 unrelated women without blood cancer),
tissue (tumor vs whole blood) and sequencing run (368OW vs P897M, blood ~2x the homopolymer error). So:

Step 1, inside each cohort separately (sample x allele). An allele is an outlier when it stands far above the same
site x length in the other samples of the SAME cohort. Technical reasons inside the cohort can veto it (strand bias,
excluded site, not reproduced in the replicate). Blood is never used to judge a single tumor allele.

Step 2, between cohorts (site x allele). Every tumor carries the same prostate cancer type, so an allele seen in most
tumors could be a recurrent cancer mutation rather than the machine. Three checks: is it also there in blood (other
people, no prostate cancer, other run)? Is it in far more of our tumors than any homopolymer indel ever is in ~4,900
public prostate tumors sequenced on Illumina? Is its fraction uniform across tumors (machine) rather than varying with
tumor content (cancer)?
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

from cohort_stats import MIN_READS, allele_grid, chrom_key, depth_table

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
COUNTS, FILTER = RES / 'hp_length_counts.tsv', RES / 'hp_read_filter.tsv'
SITE_QC, STRAND, ALN_QC = RES / 'hp_site_qc.tsv', RES / 'hp_strand_bias.tsv', RES / 'alignment_qc.tsv'
CATALOG, CATALOG_STUDIES = RES / 'prostate_catalog_hits.tsv', RES / 'prostate_catalog_studies.tsv'
POPULATION = RES / 'hp_population_annotations.tsv'

# step 1: outliers inside one cohort
Z_MIN, EXCESS_MIN, ALT_MIN = 5.0, 0.05, 10     # robust z, af above cohort median, alt reads
LAX_Z, LAX_EXCESS = 3.0, 0.02                   # "present at all" in the replicate / for the noise profile
SD_FLOOR = 0.005                                # robust SD floor
MAX_PATIENTS = 3                                # outlier in more patients of the cohort -> recurrent (step 2)
NOISY_SAMPLE_FOLD = 5                           # >= 5x the cohort median of lax outliers (and >= 20) -> noisy sample
HET, HOM = (0.35, 0.65), 0.85                   # allele fraction of one / both DNA copies
# step 2: between cohorts
SYSTEMATIC = 0.01                               # cohort median af at or above this: the allele is there in most samples
PRESENT = 0.005                                 # cohort median af at or above this: the cohort carries it too
CARRIER_AF = 0.01                               # a sample "carries" the allele at this af
P_CANCER = 1e-6                                 # binomial p below this: too common in our tumors to be a cancer mutation

SITE = ['chrom', 'start', 'end']
KEY = [*SITE, 'length']
HARD = ['excluded_site', 'strand_biased', 'not_replicated']
SOFT = ['strand_untestable', 'noisy_sample', 'sample_qc', 'site_flag']


def label(group, reasons, n_patients, af_f, af_r):
    """Step 1 label for one outlier inside its own cohort."""
    if set(reasons) & set(HARD):
        return 'noise'
    if n_patients > MAX_PATIENTS:
        return 'recurrent'
    both = [x for x in (af_f, af_r) if not pd.isna(x)]
    germ = both and (all(HET[0] <= x <= HET[1] for x in both) or all(x >= HOM for x in both))
    if group == 'tumor':
        return 'germline_or_clonal' if germ else 'somatic_candidate'
    return 'germline_like' if germ else 'blood_low_vaf'


def cohort_verdict(med_t, med_b, p_cancer):
    """Step 2 verdict for one site x allele."""
    if pd.isna(med_t) or pd.isna(med_b):
        return 'insufficient_coverage'
    if max(med_t, med_b) < SYSTEMATIC:
        return 'background'
    t, b = med_t >= PRESENT, med_b >= PRESENT
    if t and b:
        return 'machine_shared'
    if t:
        return 'machine_tumor_run' if p_cancer < P_CANCER else 'possible_cancer'
    return 'machine_blood_run'


def robust_z(grid):
    """Leave one sample out within each cohort and allele, including observed zeros."""
    g = grid.reset_index(drop=True).copy()
    if g.duplicated(['group', *KEY, 'sample']).any():
        raise ValueError("Expected one row per sample and allele")
    af = g.af.to_numpy(dtype=float)
    median = np.full(len(g), np.nan)
    sd = np.full(len(g), np.nan)
    for idx in g.groupby(['group', *KEY]).indices.values():
        n = len(idx)
        if n < 2:
            continue
        peers = np.broadcast_to(af[idx], (n, n))[~np.eye(n, dtype=bool)].reshape(n, n - 1)
        median[idx] = np.median(peers, axis=1)
        mad = np.median(np.abs(peers - median[idx, None]), axis=1)
        sd[idx] = np.maximum(1.4826 * mad, SD_FLOOR)
    g['cohort_median'], g['robust_sd'] = median, sd
    g['excess'] = g.af - median
    g['z'] = g.excess / sd
    return g


def patient(sample):
    return sample.str.extract(r'-(B\d+|VP_\d+)', expand=False)


def vcf_key(anchor, base, ref_length, length):
    """gnomAD-style REF/ALT for a run length change, anchored on the base before the run."""
    d = length - ref_length
    return anchor + base * max(0, -d), anchor + base * max(0, d)


def selfcheck():
    assert label('tumor', ['strand_biased'], 1, .1, .1) == 'noise'
    assert label('tumor', ['noisy_sample'], 1, .1, .12) == 'somatic_candidate'
    assert label('tumor', [], 5, .1, .1) == 'recurrent'
    assert label('tumor', [], 1, .5, .48) == 'germline_or_clonal'
    assert label('blood', [], 1, .52, .51) == 'germline_like'
    assert label('blood', [], 1, .5, .1) == 'blood_low_vaf'
    assert label('blood', [], 1, .95, np.nan) == 'germline_like'
    assert cohort_verdict(.004, .009, 1) == 'background'
    assert cohort_verdict(.02, .03, 1) == 'machine_shared'
    assert cohort_verdict(.02, .001, 1e-20) == 'machine_tumor_run'
    assert cohort_verdict(.02, .001, .3) == 'possible_cancer'
    assert cohort_verdict(.001, .04, 1) == 'machine_blood_run'
    assert vcf_key('C', 'A', 6, 7) == ('C', 'CA') and vcf_key('A', 'T', 8, 6) == ('ATT', 'A')
    g = pd.DataFrame({'group': 'tumor', 'chrom': 'c', 'start': 1, 'end': 5, 'length': 3,
                      'af': [0.0] * 9 + [0.2], 'sample': list('abcdefghij')})
    assert robust_z(g).z.iloc[-1] == 0.2 / SD_FLOOR


def md_table(df):
    fmt = lambda v: f'{v:.3g}' if isinstance(v, float) else str(v)
    return '\n'.join(['| ' + ' | '.join(df.columns) + ' |', '|' + '---|' * len(df.columns)] +
                     ['| ' + ' | '.join(fmt(v) for v in r) + ' |' for r in df.itertuples(index=False)])


def load():
    for p, step in [(COUNTS, 'count_homopolymer_lengths.py'), (SITE_QC, 'cohort_stats.py'),
                    (STRAND, 'strand_bias_test.py'), (ALN_QC, 'alignment_qc.py'), (CATALOG, 'fetch_prostate_catalog.py')]:
        if not p.exists():
            raise SystemExit(f'{p} missing: run scripts/{step} first')
    counts, filt = pd.read_csv(COUNTS, sep='\t'), pd.read_csv(FILTER, sep='\t')
    qc = pd.read_csv(SITE_QC, sep='\t', keep_default_na=False)
    sb = pd.read_csv(STRAND, sep='\t', keep_default_na=False, low_memory=False).rename(columns={'alt_length': 'length'})
    aln = pd.read_csv(ALN_QC, sep='\t', keep_default_na=False)
    cat = pd.read_csv(CATALOG, sep='\t')
    studies = pd.read_csv(CATALOG_STUDIES, sep='\t')
    pop = pd.read_csv(POPULATION, sep='\t', keep_default_na=False) if POPULATION.exists() else None
    return counts, filt, qc, sb, aln, cat, studies, pop


def catalog_table(cat, studies):
    """Per site x length: distinct prostate patients with exactly this run length change, and the highest rate in any
    one study (studies overlap, so rates are not summed)."""
    c = cat[cat.pure].copy()
    c['length'] = c.length.astype(int)
    per = c.groupby([*KEY, 'study']).patient.nunique().rename('k').reset_index().merge(studies[['study', 'sequenced_samples']])
    per['rate'] = per.k / per.sequenced_samples
    out = per.groupby(KEY).agg(catalog_rate_max=('rate', 'max')).reset_index()
    out = out.merge(c.groupby(KEY).patient.nunique().rename('catalog_patients').reset_index())
    prot = c.groupby(KEY).protein.agg(lambda s: s.value_counts().index[0]).rename('catalog_protein').reset_index()
    return out.merge(prot)


def noise_profile(g, lax, sb):
    rows = []
    for grp, x in g[lax & (g.site_status == 'usable')].groupby('group'):
        x = x.merge(sb[['sample', *KEY, 'status']], on=['sample', *KEY], how='left')
        n = x.groupby('sample').agg(n_lax_outliers=('af', 'size'),
                                    n_del=('length', lambda s: int((s < x.loc[s.index, 'ref_length']).sum())),
                                    strand_biased_share=('status', lambda s: round((s == 'strand_biased').mean(), 3)))
        n = n.reindex(sorted(g[g.group == grp]['sample'].unique()), fill_value=0).rename_axis('sample').reset_index()
        n.insert(1, 'group', grp)
        n['n_ins'] = n.n_lax_outliers - n.n_del
        med = n.n_lax_outliers.median()
        n['cohort_median'] = med
        n['noisy'] = n.n_lax_outliers >= max(20, NOISY_SAMPLE_FOLD * med)
        rows.append(n)
    return pd.concat(rows, ignore_index=True)


def outliers(g, lax, sb, noise, aln, cat, pop, qc, excess_min=EXCESS_MIN):
    c = g[(g.z >= Z_MIN) & (g.excess >= excess_min) & (g.alt >= ALT_MIN)].copy()
    c = c.merge(sb[['sample', *KEY, 'status', 'sb_fold']].rename(columns={'status': 'strand_status'}),
                on=['sample', *KEY], how='left')
    c['n_patients'] = c.groupby(['group', *KEY]).patient.transform('nunique')
    present = set(map(tuple, g[lax][['sample', *KEY]].itertuples(index=False)))
    samples = pd.Series(sorted(g['sample'].unique()))
    reps = {s: [o for o in samples[patient(samples) == p] if o != s] for s, p in zip(samples, patient(samples))}
    c['replicate'] = c['sample'].map(lambda s: ','.join(reps[s]))
    c['replicate_present'] = [None if not reps[r.sample] else any((o, r.chrom, r.start, r.end, r.length) in present
                                                                   for o in reps[r.sample]) for r in c.itertuples()]
    noisy, sqc = set(noise[noise.noisy]['sample']), dict(zip(aln['sample'], aln['flags']))

    def reasons(r):
        return [x for x, on in [
            ('excluded_site', r.site_status != 'usable'), ('strand_biased', r.strand_status == 'strand_biased'),
            ('not_replicated', r.replicate_present is False), ('strand_untestable', r.strand_status == 'untestable'),
            ('noisy_sample', r.sample in noisy), ('sample_qc', bool(sqc.get(r.sample))),
            ('site_flag', bool(r.site_flags))] if on]

    rs = [reasons(r) for r in c.itertuples()]
    c['reasons'] = [';'.join(r) for r in rs]
    c['label'] = [label(r.group, rr, r.n_patients, r.af_f, r.af_r) for r, rr in zip(c.itertuples(), rs)]
    c['confidence'] = np.where(c.label.isin(['noise', 'recurrent']), '',
                               np.where([bool(set(rr) & set(SOFT)) for rr in rs], 'low', 'high'))
    c = c.merge(cat, on=KEY, how='left').fillna({'catalog_patients': 0})
    c['catalog_patients'] = c.catalog_patients.astype(int)
    c = c.merge(qc[[*SITE, 'anchor']], on=SITE)
    if pop is not None:
        k = [vcf_key(r.anchor, r.base, r.ref_length, r.length) for r in c.itertuples()]
        c['pos'], c['ref'], c['alt_allele'] = c.start, [x[0] for x in k], [x[1] for x in k]
        c = c.merge(pop[['chrom', 'pos', 'ref', 'alt_allele', 'population_status', 'population_af']],
                    on=['chrom', 'pos', 'ref', 'alt_allele'], how='left').drop(columns=['pos', 'ref', 'alt_allele'])
        c['population_status'] = c.population_status.fillna('not_queried')
    c['delta'] = c.length - c.ref_length
    c['position'] = c.chrom + ':' + (c.start + 1).astype(str)
    c['run'] = c.base + '×' + c.ref_length.astype(str)
    order = {'somatic_candidate': 0, 'germline_or_clonal': 1, 'germline_like': 2, 'blood_low_vaf': 3, 'recurrent': 4,
             'noise': 5}
    c = c.assign(_g=c.group.map({'tumor': 0, 'blood': 1}), _l=c.label.map(order), _c=c.chrom.map(chrom_key))
    c = c.sort_values(['_g', '_l', 'sample', '_c', 'start', 'length'])
    cols = ['group', 'sample', 'patient', 'gene', *SITE, 'position', 'run', 'base', 'ref_length', 'length', 'delta',
            'label', 'confidence', 'reasons', 'af', 'cohort_median', 'robust_sd', 'z', 'excess', 'alt', 'dp', 'alt_f',
            'dp_f', 'af_f', 'alt_r', 'dp_r', 'af_r', 'strand_status', 'sb_fold', 'n_patients', 'replicate',
            'replicate_present', 'catalog_patients', 'catalog_protein', 'population_status', 'population_af',
            'site_status', 'site_flags']
    c = c[[x for x in cols if x in c]]
    for col in ['af', 'cohort_median', 'robust_sd', 'z', 'excess', 'af_f', 'af_r']:
        c[col] = c[col].astype(float).round(4)
    return c


def comparison(g, out, cat, studies):
    s = g[g.site_status == 'usable'].groupby(['group', *KEY]).agg(
        median=('af', 'median'), q25=('af', lambda x: x.quantile(.25)), q75=('af', lambda x: x.quantile(.75)),
        carriers=('af', lambda x: int((x >= CARRIER_AF).sum())), n=('af', 'size'),
        sd=('af', lambda x: max(SD_FLOOR, 1.4826 * (x - x.median()).abs().median()))).reset_index()
    s['detection_limit'] = s['median'] + np.maximum(EXCESS_MIN, Z_MIN * s.sd)
    w = s.drop(columns='sd').pivot_table(index=KEY, columns='group').reset_index()
    w.columns = [f'{b}_{a}' if b else a for a, b in w.columns]
    n_out = out[out.label != 'noise'].groupby(['group', *KEY]).size().unstack('group', fill_value=0)
    n_out = n_out.reindex(columns=['tumor', 'blood'], fill_value=0).add_prefix('outliers_').reset_index()
    w = w.merge(n_out, on=KEY, how='left').merge(cat, on=KEY, how='left')
    w = w.fillna({'outliers_tumor': 0, 'outliers_blood': 0, 'catalog_patients': 0, 'catalog_rate_max': 0})
    # chance of seeing this many carriers among our tumors if the allele were as common as in prostate cancer
    # (upper bound: the highest study rate, at least one patient in the largest study)
    floor = 1 / studies.sequenced_samples.max()
    rate = np.maximum(w.catalog_rate_max, floor)
    w['p_cancer'] = [binom.sf(k - 1, n, p) if n > 0 else np.nan for k, n, p in
                     zip(w.tumor_carriers.fillna(0).astype(int), w.tumor_n.fillna(0).astype(int), rate)]
    w['verdict'] = [cohort_verdict(t, b, p) for t, b, p in zip(w.tumor_median, w.blood_median, w.p_cancer)]
    w.loc[w.verdict == 'insufficient_coverage', 'p_cancer'] = np.nan
    w['tumor_spread'] = (w.tumor_q75 - w.tumor_q25) / w.tumor_median.where(w.tumor_median > 0)
    w = w.merge(g[[*SITE, 'gene', 'base', 'ref_length']].drop_duplicates(), on=SITE)
    w['delta'] = w.length - w.ref_length
    w['position'] = w.chrom + ':' + (w.start + 1).astype(str)
    w['run'] = w.base + '×' + w.ref_length.astype(str)
    order = {'possible_cancer': 0, 'machine_tumor_run': 1, 'machine_shared': 2,
             'machine_blood_run': 3, 'background': 4, 'insufficient_coverage': 5}
    w = w.assign(_v=w.verdict.map(order), _c=w.chrom.map(chrom_key)).sort_values(
        ['_v', 'tumor_median', '_c', 'start', 'length'], ascending=[True, False, True, True, True])
    cols = ['gene', *SITE, 'position', 'run', 'base', 'ref_length', 'length', 'delta', 'verdict',
            'tumor_median', 'tumor_q25', 'tumor_q75', 'tumor_spread', 'tumor_carriers', 'tumor_n', 'tumor_detection_limit',
            'blood_median', 'blood_q25', 'blood_q75', 'blood_carriers', 'blood_n', 'blood_detection_limit',
            'outliers_tumor', 'outliers_blood', 'catalog_patients', 'catalog_rate_max', 'catalog_protein', 'p_cancer']
    w = w[cols]
    for col in [c for c in cols if c.endswith(('median', 'q25', 'q75', 'spread', 'limit', 'rate_max'))]:
        w[col] = w[col].astype(float).round(4)
    w['p_cancer'] = w.p_cancer.map(lambda p: '' if pd.isna(p) else f'{p:.2e}')
    for col in ['tumor_carriers', 'tumor_n', 'blood_carriers', 'blood_n', 'outliers_tumor', 'outliers_blood',
                'catalog_patients']:
        w[col] = w[col].astype('Int64')
    return w


def report(out, cmp, noise, studies, cat):
    n_cat = int(studies.sequenced_samples.sum())
    L = ['# Two-cohort rules: noise, germline or somatic at homopolymers', '',
         'Generated by `scripts/two_cohort_rules.py`. Tumor cohort: 38 prostate cancers (men, run 368OW). Blood cohort: '
         '29 whole blood samples from unrelated women without blood cancer (run P897M). The cohorts are never pooled.', '',
         '## Rules', '',
         f'**Step 1, inside each cohort (sample × allele).** Outlier = robust z ≥ {Z_MIN:g} against the other samples of '
         f'the same cohort (≥ {MIN_READS} reads), ≥ {100 * EXCESS_MIN:g} percentage points above the cohort median, ≥ {ALT_MIN} alt reads. '
         f'Vetoes (→ `noise`): {", ".join(HARD)}. Outlier in > {MAX_PATIENTS} patients of the cohort → `recurrent` '
         f'(judged in step 2). Otherwise by allele fraction on both strands: {HET[0]:.0%}–{HET[1]:.0%} or ≥ {HOM:.0%} → '
         '`germline_or_clonal` (tumor; no matched normal to tell them apart) / `germline_like` (blood); lower → '
         '`somatic_candidate` (tumor) / `blood_low_vaf` (blood: noise or clonal blood cells). Confidence is `low` when '
         f'any of {", ".join(SOFT)} applies.', '',
         f'**Step 2, between cohorts (site × allele).** Systematic = cohort median ≥ {SYSTEMATIC:.0%}; a cohort carries '
         f'it when its median ≥ {PRESENT:.1%}. Both above the presence threshold, at least one systematic → `machine_shared` (also in women without prostate '
         'cancer, on another run). Missing either cohort → `insufficient_coverage`. Tumor only (blood measured below threshold) → compare with public prostate cancers: a sample carries the allele at '
         f'af ≥ {CARRIER_AF:.0%}; binomial p of that many carriers among our tumors at the highest rate seen in any '
         f'prostate study. p < {P_CANCER:g} → `machine_tumor_run`, else `possible_cancer`. Blood only → '
         '`machine_blood_run`.', '',
         f'Prostate catalogue: {len(studies)} cBioPortal studies, {n_cat} sequenced tumors (studies overlap), Illumina; '
         f'{int(cat.pure.sum())} homopolymer length changes at panel sites. The most frequent one is in '
         f'{cat[cat.pure].groupby(KEY).patient.nunique().max()} distinct patients.', '',
         f'The rate floor is 1/{studies.sequenced_samples.max()}. Coverage and platform differences limit '
         'interpretation. The binomial tail measures compatibility with an assumed carrier rate. '
         'It does not estimate cancer probability. [Validation](cohort_validation.md).', '',
         '## Step 1 labels', '',
         md_table(out.assign(c=out.confidence.replace('', '-')).groupby(['group', 'label', 'c']).size()
                  .rename('rows').reset_index().rename(columns={'c': 'confidence'})), '',
         '## Noisy samples (per cohort)', '',
         md_table(noise[noise.noisy][['group', 'sample', 'n_lax_outliers', 'cohort_median', 'n_del', 'n_ins',
                                      'strand_biased_share']]), '']
    cols = ['group', 'sample', 'gene', 'position', 'run', 'delta', 'confidence', 'reasons', 'af', 'cohort_median', 'z',
            'alt', 'dp', 'af_f', 'af_r', 'strand_status', 'catalog_patients', 'population_status']
    for lab in ['somatic_candidate', 'germline_or_clonal', 'germline_like', 'blood_low_vaf', 'recurrent']:
        x = out[out.label == lab]
        L += [f'### {lab} ({len(x)})', '', md_table(x[[c for c in cols if c in x]]) if len(x) else 'None.', '']
    v = cmp.verdict.value_counts().rename_axis('verdict').reset_index(name='alleles')
    L += ['## Step 2 verdicts (usable sites, non-reference alleles)', '', md_table(v), '']
    ccols = ['gene', 'position', 'run', 'delta', 'tumor_median', 'tumor_spread', 'tumor_carriers', 'tumor_n',
             'blood_median', 'blood_carriers', 'blood_n', 'catalog_patients', 'p_cancer']
    for name in ['possible_cancer', 'machine_tumor_run']:
        x = cmp[cmp.verdict == name]
        L += [f'### {name} ({len(x)})', '', md_table(x[ccols]) if len(x) else 'None.', '']
    x = cmp[cmp.verdict == 'machine_shared'].head(10)
    L += ['### machine_shared, top 10 by tumor median', '', md_table(x[ccols]), '']
    hot = cmp[cmp.catalog_patients >= 2].sort_values('catalog_patients', ascending=False)
    L += ['## Known prostate cancer homopolymer frameshifts: can we see them?', '',
          'Detection limit is a full-cohort AF reference. Individual calls use leave-one-out median and MAD plus ≥10 alternate reads.', '',
          md_table(hot[['gene', 'position', 'run', 'delta', 'catalog_protein', 'catalog_patients', 'tumor_median',
                        'tumor_detection_limit', 'outliers_tumor', 'verdict']]), '']
    return '\n'.join(L)


def screen_grid(counts, filt, qc):
    g = allele_grid(counts, depth_table(filt), shared_lengths=True)
    g = g.merge(qc[[*SITE, 'gene', 'base', 'ref_length', 'status', 'flags']].rename(
        columns={'status': 'site_status', 'flags': 'site_flags'}), on=SITE)
    g = robust_z(g[g.length != g.ref_length])
    g['patient'] = patient(g['sample'])
    return g


if __name__ == '__main__':
    selfcheck()
    counts, filt, qc, sb, aln, cat, studies, pop = load()
    g = screen_grid(counts, filt, qc)
    lax = (g.z >= LAX_Z) & (g.excess >= LAX_EXCESS)

    noise = noise_profile(g, lax, sb)
    noise = noise.merge(aln[['sample', 'reads', 'flags']].rename(columns={'flags': 'sample_qc'}), how='left')
    ctab = catalog_table(cat, studies)
    out = outliers(g, lax, sb, noise, aln, ctab, pop, qc)
    cmp = comparison(g, out, ctab, studies)

    out.to_csv(RES / 'hp_cohort_outliers.tsv', sep='\t', index=False)
    cmp.to_csv(RES / 'hp_cohort_comparison.tsv', sep='\t', index=False)
    noise.to_csv(RES / 'hp_sample_noise.tsv', sep='\t', index=False)
    (RES / 'two_cohort_report.md').write_text(report(out, cmp, noise, studies, cat))
    print(out.groupby(['group', 'label']).size().to_string())
    print(cmp.verdict.value_counts().to_string())
