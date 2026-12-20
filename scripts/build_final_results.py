"""Collect the important results into final_results/ (the folder to read first).

    python scripts/build_final_results.py

1_warmup/            part 1: homopolymers >= 4, ranked by length            (copied from results/)
2_cohort_stability/  part 2: per-sample and cohort stability, BED, ranking  (copied + least_stable_sites.tsv)
3_classification/    noise / germline / somatic: one table per allele and per sample, every method side by side
4_other_checks/      reports and figures of the checks behind the methods  (copied from results/)

Every file in results/ is written by a script or notebook; this one only copies and joins them.
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
OUT = ROOT / 'final_results'
SITE = ['chrom', 'start', 'end']
KEY = ['sample', 'chrom', 'start', 'length']

COPY = {
    '1_warmup': ['warmup_homopolymers.tsv'],
    '2_cohort_stability': ['homopolymer_hotspots_strict.bed', 'homopolymer_hotspots.bed', 'hp_cohort_stats.tsv',
                           'hp_sample_alleles.tsv', 'hp_length_counts.tsv', 'hp_site_qc.tsv', 'hp_read_filter.tsv',
                           'alignment_qc.tsv', 'amplicon_depth.tsv'],
    '3_classification': ['hp_cohort_outliers.tsv', 'hp_cohort_comparison.tsv', 'needlestack_comparison.tsv',
                         'clinvar_hits.tsv'],
    '4_other_checks': ['error_pattern.png', 'error_pattern_report.md', 'spike_in.png', 'spike_in_report.md',
                       'spike_in_summary.tsv', 'pooled_msi.png', 'pooled_msi_report.md', 'msi_report.md',
                       'msi_scores.tsv', 'depth_bootstrap_report.md', 'strand_bias_report.md',
                       'two_cohort_report.md', 'cohort_validation.md', 'needlestack_report.md',
                       'catalog_cooccurrence_report.md', 'catalog_cooccurrence.tsv'],
}

# Dzvinka's clustering (notebooks_dzvinka/umap_features.ipynb) keeps its embedding in work/, outside git.
# Its saved output lists these alleles as the most isolated rows (k-nearest-neighbour distance percentile).
CLUSTERING = {('IonXpress_001-VP_4251_HS_v2', 'chr10', 89720811, 7): 1.0000,
              ('IonXpress_018-B340', 'chr2', 29443611, 5): 0.9992,
              ('IonXpress_018-B340', 'chr3', 178916780, 4): 0.9981,
              ('IonXpress_018-B340', 'chr7', 116411895, 5): 0.9974}

SUPPORT_RULES = {'germline_like', 'germline_or_clonal', 'somatic_candidate', 'blood_low_vaf'}
SUPPORT_CLASSIFIER = {'somatic_candidate', 'likely_germline'}


def read(name):
    return pd.read_csv(RES / name, sep='\t', low_memory=False)


def least_stable(stats, qc):
    per_site = stats.drop_duplicates(['group', *SITE])
    inst = per_site.pivot_table(index=SITE, columns='group', values='instability')
    inst = inst.rename(columns=lambda g: f'instability_{g}').reset_index()

    alt = stats[stats.length != stats.ref_length].copy()
    alt['delta'] = alt.length - alt.ref_length
    top = (alt.sort_values('af_median', ascending=False).drop_duplicates(['group', *SITE])
              .pivot_table(index=SITE, columns='group', values=['delta', 'af_median'], aggfunc='first'))
    top.columns = [f'top_alt_{"af" if v == "af_median" else "delta"}_{g}' for v, g in top.columns]
    top = top.reset_index()

    site = qc[[*SITE, 'gene', 'amplicon', 'base', 'ref_length', 'status', 'reasons', 'flags']]
    t = site.merge(inst, on=SITE, how='left').merge(top, on=SITE, how='left')
    t['_excluded'] = t.status != 'usable'
    t = t.sort_values(['_excluded', 'instability_tumor'], ascending=[True, False], na_position='last')
    t.insert(0, 'rank', range(1, len(t) + 1))
    return t[['rank', *SITE, 'gene', 'amplicon', 'base', 'ref_length', 'status',
              'instability_tumor', 'instability_blood',
              'top_alt_delta_tumor', 'top_alt_af_tumor', 'top_alt_delta_blood', 'top_alt_af_blood',
              'reasons', 'flags']]


def calls_by_method():
    """One row per sample x allele that at least one method did not dismiss outright."""
    rules = read('hp_cohort_outliers.tsv')
    clf = read('hp_variant_classification.tsv')
    sw = read('hp_shearwater.tsv')
    ns = read('needlestack_comparison.tsv')
    step2 = read('hp_cohort_comparison.tsv')
    sb = read('hp_strand_bias.tsv').rename(columns={'alt_length': 'length'})
    clinvar = read('clinvar_hits.tsv')
    noisy = read('hp_sample_noise.tsv').set_index('sample').noisy

    keys = pd.concat([rules[KEY],
                      clf.loc[clf.label.isin(SUPPORT_CLASSIFIER), KEY],
                      sw.loc[sw.call | sw.call_or, KEY],
                      ns[KEY]]).drop_duplicates()

    base = clf[[*KEY, 'group', 'gene', 'base', 'ref_length', 'end', 'dp', 'alt', 'af', 'af_f', 'af_r',
                'population_status', 'population_af']]
    t = keys.merge(base, on=KEY, how='left')
    t['change'] = (t.base + '×' + t.ref_length.astype('Int64').astype(str) + ' → ' + t.base + '×'
                   + t.length.astype(str))
    t['position'] = t.chrom + ':' + (t.start + 1).astype(str)
    t['noisy_sample'] = t['sample'].map(noisy).fillna(False).astype(bool)

    s = sb[[*KEY, 'status', 'q_fisher']].rename(columns={'status': 'strand_test', 'q_fisher': 'strand_q'})
    t = t.merge(s, on=KEY, how='left')

    r = rules[[*KEY, 'label', 'confidence', 'reasons', 'z']].rename(columns={
        'label': 'rules_step1', 'confidence': 'rules_confidence', 'reasons': 'rules_reasons', 'z': 'rules_z'})
    t = t.merge(r, on=KEY, how='left')
    t['rules_step1'] = t.rules_step1.fillna('not_an_outlier')
    v = step2[[*SITE, 'length', 'verdict', 'catalog_patients']].rename(columns={'verdict': 'rules_step2_allele'})
    t = t.merge(v.drop(columns='end'), on=['chrom', 'start', 'length'], how='left')

    t = t.merge(clf[[*KEY, 'label']].rename(columns={'label': 'classifier'}), on=KEY, how='left')

    w = sw[[*KEY, 'call', 'call_or', 'post_and']].rename(columns={
        'call': 'shearwater_both_strands', 'call_or': 'shearwater_one_strand', 'post_and': 'shearwater_posterior'})
    t = t.merge(w, on=KEY, how='left')
    for c in ['shearwater_both_strands', 'shearwater_one_strand']:
        t[c] = t[c].eq(True)

    n = ns[[*KEY, 'qval', 'ft']].rename(columns={'qval': 'needlestack_qval', 'ft': 'needlestack_filter'})
    t = t.merge(n, on=KEY, how='left')
    t['needlestack'] = np.where(t.needlestack_filter.notna(), 'called', 'not_called')

    t['clustering_isolation_pct'] = [CLUSTERING.get((a, c, s_, l)) for a, c, s_, l in
                                     zip(t['sample'], t.chrom, t.start, t.length)]

    clinvar['delta'] = clinvar.delta.astype(int)
    cv = clinvar[['sample', 'position', 'delta', 'clinvar_id', 'title', 'germline_classification']].rename(
        columns={'title': 'clinvar_title', 'germline_classification': 'clinvar_class'})
    t['delta'] = t.length - t.ref_length
    t = t.merge(cv, on=['sample', 'position', 'delta'], how='left')

    t['n_methods_agree'] = (t.rules_step1.isin(SUPPORT_RULES).astype(int) + t.classifier.isin(SUPPORT_CLASSIFIER)
                            + t.shearwater_both_strands + (t.needlestack == 'called'))

    def verdict(r):
        if r.strand_test == 'strand_biased':
            return 'noise: one strand only'
        if r.n_methods_agree == 4 and not r.noisy_sample:
            return 'real: inherited (germline-like)' if 0.35 <= r.af <= 0.65 else 'real: somatic candidate'
        if r.n_methods_agree >= 3:
            return 'unconfirmed: noisy sample' if r.noisy_sample else 'candidate'
        return 'likely noise'

    t['verdict'] = t.apply(verdict, axis=1)
    order = {'real: inherited (germline-like)': 0, 'real: somatic candidate': 1, 'candidate': 2,
             'unconfirmed: noisy sample': 3, 'likely noise': 4, 'noise: one strand only': 5}
    t = t.sort_values(['verdict', 'n_methods_agree', 'af'], key=lambda c: c.map(order) if c.name == 'verdict' else c,
                      ascending=[True, False, False])
    cols = ['verdict', 'n_methods_agree', 'sample', 'group', 'gene', 'position', 'change', 'af', 'alt', 'dp',
            'af_f', 'af_r', 'noisy_sample', 'strand_test', 'strand_q',
            'rules_step1', 'rules_confidence', 'rules_z', 'rules_reasons', 'rules_step2_allele',
            'classifier', 'shearwater_both_strands', 'shearwater_one_strand', 'shearwater_posterior',
            'needlestack', 'needlestack_qval', 'needlestack_filter', 'clustering_isolation_pct',
            'clinvar_id', 'clinvar_class', 'clinvar_title', 'catalog_patients', 'population_status',
            'population_af', *SITE, 'ref_length', 'length']
    return t[cols]


def samples_by_method(calls):
    aln = read('alignment_qc.tsv')[['sample', 'group', 'reads', 'depth_median', 'on_target_frac']]
    noise = read('hp_sample_noise.tsv')[['sample', 'n_lax_outliers', 'strand_biased_share', 'noisy']]
    msi = read('msi_scores.tsv')[['sample', 'msi_score', 'flag', 'pattern']].rename(
        columns={'flag': 'msi_screen_flag', 'pattern': 'msi_screen_pattern'})
    pooled = read('pooled_msi.tsv')
    pooled = pooled[pooled.site_set.str.startswith('long')][['sample', 'D_z', 'D_fwd_z', 'D_rev_z', 'msi_like']]
    pooled = pooled.rename(columns={'D_z': 'pooled_deletion_z', 'D_fwd_z': 'pooled_deletion_z_fwd',
                                    'D_rev_z': 'pooled_deletion_z_rev', 'msi_like': 'pooled_msi_like'})
    t = aln.merge(noise, on='sample', how='left').merge(msi, on='sample', how='left').merge(pooled, on='sample',
                                                                                          how='left')
    g = calls.groupby('sample')
    counts = pd.DataFrame({
        'rules_calls': g.rules_step1.apply(lambda x: x.isin(SUPPORT_RULES).sum()),
        'classifier_calls': g.classifier.apply(lambda x: x.isin(SUPPORT_CLASSIFIER).sum()),
        'shearwater_both_strands': g.shearwater_both_strands.sum(),
        'shearwater_one_strand': g.shearwater_one_strand.sum(),
        'needlestack_calls': g.needlestack.apply(lambda x: (x == 'called').sum()),
        'real_or_candidate': g.verdict.apply(lambda x: x.str.startswith(('real', 'candidate')).sum()),
    })
    t = t.merge(counts, left_on='sample', right_index=True, how='left')
    num = counts.columns
    t[num] = t[num].fillna(0).astype(int)
    return t.sort_values(['group', 'n_lax_outliers'], ascending=[False, False])


def main():
    for sub, files in COPY.items():
        d = OUT / sub
        d.mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copy2(RES / f, d / f)
    t = least_stable(read('hp_cohort_stats.tsv'), read('hp_site_qc.tsv'))
    t.to_csv(OUT / '2_cohort_stability' / 'least_stable_sites.tsv', sep='\t', index=False, float_format='%.4f')

    calls = calls_by_method()
    calls.to_csv(OUT / '3_classification' / 'calls_by_method.tsv', sep='\t', index=False, float_format='%.4g')
    samples = samples_by_method(calls)
    samples.to_csv(OUT / '3_classification' / 'samples_by_method.tsv', sep='\t', index=False, float_format='%.4g')

    print(calls.verdict.value_counts().to_string())
    print(calls[calls.n_methods_agree >= 3][['verdict', 'sample', 'gene', 'change', 'af', 'n_methods_agree',
                                             'clinvar_class']].to_string(index=False))
    print(f'{len(calls)} sample x allele rows, {len(samples)} samples -> {OUT}')


if __name__ == '__main__':
    main()
