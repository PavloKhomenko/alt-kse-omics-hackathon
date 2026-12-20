"""Exploratory review order. Prior labels and independent checks are annotations only."""
import numpy as np
import pandas as pd

from panel_anomaly import ID
from panel_read_ml import RES, KEY, OUT, save

STRATEGIES = ['balanced', 'z', 'lof', 'isolation', 'local_if', 'evidence', 'review']


def prioritize(d):
    d = d.copy()
    # Three equally weighted blocks: two-strand excess, standardized excess, anomaly ranks.
    d['evidence'] = -(np.log(d.balanced_rank)+np.log(d.z_rank)
                      + (np.log(d.lof_rank)+np.log(d.local_if_rank))/2)/3
    usable = ((d.ref_length == 4) & (d.length == 3) & (d.shared_loss >= 3)
              & (d.shared_loss <= d.alt) & d.support_risk.notna())
    # Attenuate only the measured fraction. Unavailable read evidence is neutral.
    d['read_adjustment'] = ((d.support_risk-d.risk).clip(lower=0) *
                            d.shared_loss/d.alt).where(usable)
    d['review'] = d.evidence+np.log1p(-d.read_adjustment.fillna(0))
    for name in ('evidence','review'):
        d[name+'_rank'] = d.groupby('group')[name].rank(ascending=False, method='min')
    return d


def main():
    a = pd.read_table(OUT/'anomalies.tsv')
    r = pd.read_table(OUT/'alt_read_risk.tsv').assign(length=3)
    a = a.merge(r, how='left', on=ID, validate='1:1')
    if (a.shared_loss > a.alt).any() or (a.shared > a.dp).any():
        raise ValueError('Read support disagrees with ALT')
    d = prioritize(a)
    ns = pd.read_table(RES/'needlestack_comparison.tsv')[ID+['qval']]
    sample = pd.read_table(RES/'msi_scores.tsv')[['sample','flag','msi_score']]
    check = pd.read_table(RES/'hp_cohort_outliers.tsv')[ID+['label']].rename(columns={'label':'cohort_rule'})
    d = d.merge(ns, on=ID, how='left', validate='1:1').merge(sample, on='sample', validate='m:1')
    # Cross-run barcode is a technical review clue only. Missing rows remain unavailable.
    d['barcode'] = d['sample'].str.extract(r'IonXpress_(\d+)', expand=False)
    other = d[['group','barcode',*KEY,'length','af']].rename(columns={'af':'other_run_af'})
    other['group'] = other.group.map({'blood':'tumor', 'tumor':'blood'})
    d = d.merge(other, on=['group','barcode',*KEY,'length'], how='left', validate='1:1')
    d = d.merge(check, on=ID, how='left', validate='1:1')
    d = d.merge(pd.read_table(OUT/'alt_regions.tsv')[KEY+['combined']], on=KEY, how='left', validate='m:1')
    rows = []
    for group, data in d.groupby('group'):
        for name in STRATEGIES:
            t = data.nsmallest(20, name+'_rank')
            rows.append(dict(group=group, method=name, n=len(data), flagged_sample=t.flag.sum(),
                             needlestack=t.qval.notna().sum(), samples=t['sample'].nunique(),
                             loci=len(t.drop_duplicates(KEY)),
                             rule_shortlist=t.label.isin(['somatic_candidate','likely_germline']).sum(),
                             cohort_shortlist=t.cohort_rule.isin(['somatic_candidate','germline_like']).sum()))
    save(pd.DataFrame(rows), 'agreement')
    cols = ['group','review_rank','evidence_rank',*ID,'gene','ref_length','af','af_f','af_r','balanced',
            'z','local_if_rank','lof_rank','read_adjustment','combined','barcode','other_run_af','msi_score','flag','qval','label','cohort_rule']
    d = d.sort_values(['group','review_rank',*ID])
    save(d.loc[(d.review_rank <= 20) | d.qval.notna() | d.cohort_rule.notna()
               | d.label.isin(['somatic_candidate','likely_germline']), cols], 'review')
    save(d.loc[d.read_adjustment.notna(), [*ID,'evidence_rank','read_adjustment','review_rank']], 'adjustments')


if __name__ == '__main__':
    main()
