"""Do homopolymer mutations pile up in the same prostate tumors, and is broken DNA repair (MSI) the reason?

Usage: python scripts/catalog_cooccurrence.py            (first run needs internet; the fetched table is kept)
       python scripts/catalog_cooccurrence.py --refresh  (fetch again)

Input:  results/prostate_catalog_hits.tsv (from fetch_prostate_catalog.py): public prostate tumors with a pure
        homopolymer length change at one of our panel sites.
Fetch:  cBioPortal public API, the same 6 studies. Sent: study names and 4 gene names (MLH1, MSH2, MSH6, PMS2).
        Per sample: tumor mutation burden (TMB), MSI score where the study has one, truncating mutations in the 4
        mismatch-repair genes -> results/prostate_catalog_samples.tsv
Output: results/catalog_cooccurrence.tsv (one row per person), results/catalog_cooccurrence_report.md

Steps:
1. One person = one row. The studies overlap (the same man in several studies): MSK, TCGA, P1000 and CPC-GENE share
   patient ids; SU2C uses its own ids, so its samples are matched to P1000 patients by sample name.
2. Shuffle test: each homopolymer site keeps its number of carriers, the carriers are drawn at random from all
   sequenced people. How often do >= the observed number of people carry 2+ different sites by chance?
3. Repair signs per person: MSI-high (MSK MSIsensor >= 10; TCGA MANTIS >= 0.4), truncating mutation in a
   mismatch-repair gene, high TMB (>= 10 mutations/Mb). Compared between people with 0, 1 and 2+ homopolymer hits.
"""
import json
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

from two_cohort_rules import md_table

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
API = 'https://www.cbioportal.org/api'
STUDIES = ['prad_tcga_pan_can_atlas_2018', 'prad_p1000', 'prad_su2c_2019', 'prad_msk_stopsack_2021',
           'prad_cpcg_2017', 'prad_mcspc_mskcc_2020']
MMR = ['MLH1', 'MSH2', 'MSH6', 'PMS2']
TRUNC = {'Frame_Shift_Del', 'Frame_Shift_Ins', 'Nonsense_Mutation', 'Splice_Site', 'Translation_Start_Site',
         'Nonstop_Mutation'}
ATTR = ['TMB_NONSYNONYMOUS', 'MSI_SCORE', 'MSI_TYPE', 'MSI_SCORE_MANTIS', 'MSI_SENSOR_SCORE']
MSK_MSI_H, MANTIS_MSI_H, TMB_HIGH = 10.0, 0.4, 10.0
B, SEED = 10000, 7
SAMPLES = RES / 'prostate_catalog_samples.tsv'


def call(path, body=None):
    req = urllib.request.Request(API + path, data=None if body is None else json.dumps(body).encode(),
                                 headers={'Content-Type': 'application/json', 'Accept': 'application/json'},
                                 method='GET' if body is None else 'POST')
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.load(r)


def su2c_person(sample, p1000_ids):
    """SU2C sample name -> P1000 patient id when the name starts with one (e.g. SC_9008-Tumor -> SC_9008)."""
    best = None
    for p in p1000_ids:
        if sample.startswith(p) and (len(sample) == len(p) or sample[len(p)] in '-_.') and \
                (best is None or len(p) > len(best)):
            best = p
    return best


def selfcheck():
    ids = {'SC_9008', 'SC_900', 'PM172', 'MO_1095'}
    assert su2c_person('SC_9008-Tumor', ids) == 'SC_9008'
    assert su2c_person('PM172-TM', ids) == 'PM172'
    assert su2c_person('MO_1095_T', ids) == 'MO_1095'
    assert su2c_person('WCM89_X1', ids) is None
    hits = pd.DataFrame({'person': ['a', 'a', 'b', 'c'], 'site': [1, 2, 1, 3]})
    obs, null = shuffle_test(hits, ['a', 'b', 'c', 'd', 'e'], b=200)
    assert obs == 1 and len(null) == 200 and null.max() <= 2


def fetch():
    per_study = {}
    for st in STUDIES:
        try:
            sl, ids = f'{st}_sequenced', call(f'/sample-lists/{st}_sequenced/sample-ids')
        except Exception:
            sl, ids = f'{st}_all', call(f'/sample-lists/{st}_all/sample-ids')
        smp = pd.DataFrame(call(f'/studies/{st}/samples'))[['sampleId', 'patientId']]
        smp = smp[smp.sampleId.isin(set(ids))].rename(columns={'sampleId': 'sample', 'patientId': 'patient'})
        smp['study'] = st
        for a in ATTR:
            try:
                d = call(f'/studies/{st}/clinical-data?clinicalDataType=SAMPLE&attributeId={a}')
            except Exception:
                d = []
            if d:
                smp = smp.merge(pd.DataFrame(d)[['sampleId', 'value']].rename(
                    columns={'sampleId': 'sample', 'value': a.lower()}), on='sample', how='left')
        per_study[st] = (sl, smp)
        print(st, len(smp), 'sequenced samples')
    gid = {g['hugoGeneSymbol']: g['entrezGeneId'] for g in call('/genes/fetch?geneIdType=HUGO_GENE_SYMBOL', MMR)}
    rows = []
    for st, (sl, smp) in per_study.items():
        muts = call(f'/molecular-profiles/{st}_mutations/mutations/fetch?projection=DETAILED',
                    {'entrezGeneIds': list(gid.values()), 'sampleListId': sl})
        name = {v: k for k, v in gid.items()}
        mm = [(x['sampleId'], f"{name[x['entrezGeneId']]}:{x.get('proteinChange')}") for x in muts
              if x.get('mutationType') in TRUNC]
        mm = pd.DataFrame(mm, columns=['sample', 'mmr']).groupby('sample').mmr.agg(';'.join).reset_index()
        rows.append(smp.merge(mm, on='sample', how='left'))
    out = pd.concat(rows, ignore_index=True)
    for c in ATTR:
        if c.lower() not in out:
            out[c.lower()] = pd.NA
    out = out[['study', 'sample', 'patient', 'tmb_nonsynonymous', 'msi_score', 'msi_type', 'msi_score_mantis',
               'msi_sensor_score', 'mmr']]
    out.to_csv(SAMPLES, sep='\t', index=False)
    return out


def add_person(df, p1000_ids):
    def key(r):
        if r.study == 'prad_su2c_2019':
            return su2c_person(r['sample'], p1000_ids) or f'su2c:{r.patient}'
        return r.patient
    df = df.copy()
    df['person'] = df.apply(key, axis=1)
    return df


def shuffle_test(hits, pool, b=B, seed=SEED):
    """hits: person, site (one row per person and site). Returns observed and null counts of people with 2+ sites."""
    obs = int((hits.groupby('person').site.nunique() >= 2).sum())
    k = hits.groupby('site').person.nunique().to_numpy()
    rng = np.random.default_rng(seed)
    n = len(pool)
    null = np.empty(b, dtype=int)
    for i in range(b):
        cnt = np.zeros(n, dtype=int)
        for kk in k:
            cnt[rng.choice(n, kk, replace=False)] += 1
        null[i] = (cnt >= 2).sum()
    return obs, null


def num(s):
    return pd.to_numeric(s, errors='coerce')


def share(x):
    return f'{x.sum()}/{x.notna().sum() if x.dtype == object else len(x)}'


def main():
    selfcheck()
    smp = pd.read_csv(SAMPLES, sep='\t') if SAMPLES.exists() and '--refresh' not in sys.argv else fetch()
    p1000_ids = set(smp.loc[smp.study == 'prad_p1000', 'patient'])
    smp = add_person(smp, p1000_ids)

    hits = pd.read_csv(RES / 'prostate_catalog_hits.tsv', sep='\t')
    hits = hits[hits.pure == True].copy()  # noqa: E712
    hits = add_person(hits, p1000_ids)
    hits['site'] = hits.gene + ' ' + hits.chrom + ':' + (hits.start + 1).astype(str) + ' ' + hits.base + '×' + \
        hits.ref_length.astype(str)
    missing = set(hits.person) - set(smp.person)
    assert not missing, missing
    hp = hits.drop_duplicates(['person', 'site'])

    # one row per person
    smp['tmb'] = num(smp.tmb_nonsynonymous)
    smp['msi_h_msk'] = np.where(num(smp.msi_score).notna(), num(smp.msi_score) >= MSK_MSI_H, np.nan)
    smp['msi_h_tcga'] = np.where(num(smp.msi_score_mantis).notna(), num(smp.msi_score_mantis) >= MANTIS_MSI_H, np.nan)
    g = smp.groupby('person')
    per = pd.DataFrame({
        'studies': g.study.agg(lambda s: ','.join(sorted(set(s)))),
        'samples': g['sample'].nunique(),
        'tmb_max': g.tmb.max(),
        'msi_score_msk': g.msi_score.agg(lambda s: num(s).max()),
        'msi_mantis_tcga': g.msi_score_mantis.agg(lambda s: num(s).max()),
        'msi_measured': g.apply(lambda d: bool(d.msi_h_msk.notna().any() or d.msi_h_tcga.notna().any())),
        'msi_high': g.apply(lambda d: bool((d.msi_h_msk == 1).any() or (d.msi_h_tcga == 1).any())),
        'mmr_truncating': g.mmr.agg(lambda s: ';'.join(sorted({y for x in s.dropna() for y in x.split(';')}))),
    })
    per['mmr_truncating'] = per.mmr_truncating.replace('', np.nan)
    per['tmb_high'] = per.tmb_max >= TMB_HIGH
    per['hp_sites'] = hp.groupby('person').site.nunique().reindex(per.index).fillna(0).astype(int)
    per['hp_hits'] = hp.groupby('person').apply(
        lambda d: '; '.join(d.site + ' ' + d.protein.fillna(''))).reindex(per.index)
    per['repair_sign'] = per.msi_high | per.mmr_truncating.notna() | per.tmb_high
    per['hp_group'] = pd.cut(per.hp_sites, [-1, 0, 1, 99], labels=['0', '1', '2+']).astype(str)
    per.index.name = 'person'
    per.sort_values(['hp_sites', 'tmb_max'], ascending=False).to_csv(
        RES / 'catalog_cooccurrence.tsv', sep='\t', float_format='%.3f')

    # 1. shuffle test
    obs, null = shuffle_test(hp, list(per.index))
    p_shuffle = (np.sum(null >= obs) + 1) / (B + 1)

    # 2. repair signs by group
    rows = []
    for grp, d in per.groupby('hp_group'):
        m = d[d.msi_measured]
        rows.append({'homopolymer sites hit': grp, 'people': len(d),
                     'median TMB (mut/Mb)': round(d.tmb_max.median(), 2),
                     'TMB >= 10': f'{int(d.tmb_high.sum())} ({d.tmb_high.mean():.1%})',
                     'MSI-high (where measured)': f'{int(m.msi_high.sum())}/{len(m)}',
                     'MMR gene truncated': f'{int(d.mmr_truncating.notna().sum())} ({d.mmr_truncating.notna().mean():.1%})',
                     'any repair sign': f'{int(d.repair_sign.sum())} ({d.repair_sign.mean():.1%})'})
    tab = pd.DataFrame(rows)
    hit = per.hp_sites >= 1
    multi = per.hp_sites >= 2
    t_any = pd.crosstab(per.repair_sign, hit).reindex(index=[True, False], columns=[True, False], fill_value=0)
    or_any, p_any = fisher_exact(t_any)
    t_multi = pd.crosstab(per[hit].repair_sign, multi[hit]).reindex(index=[True, False], columns=[True, False],
                                                                     fill_value=0)
    or_multi, p_multi = fisher_exact(t_multi)
    tm = per.dropna(subset=['tmb_max'])
    p_tmb = mannwhitneyu(tm[tm.hp_sites >= 1].tmb_max, tm[tm.hp_sites == 0].tmb_max).pvalue
    sign = per[per.repair_sign]
    hit_rate_sign, hit_rate_rest = hit[per.repair_sign].mean(), hit[~per.repair_sign].mean()

    # the same test without the repair-sign people
    rest = per[~per.repair_sign]
    obs_r, null_r = shuffle_test(hp[hp.person.isin(rest.index)], list(rest.index))
    p_r = (np.sum(null_r >= obs_r) + 1) / (B + 1)

    site_tab = hp.merge(per[['repair_sign']], left_on='person', right_index=True).groupby('site').agg(
        carriers=('person', 'nunique'), with_repair_sign=('repair_sign', 'sum')).sort_values(
        'carriers', ascending=False).head(10).reset_index()
    site_tab['share'] = (site_tab.with_repair_sign / site_tab.carriers).map('{:.0%}'.format)
    multi_tab = per[multi][['studies', 'tmb_max', 'msi_score_msk', 'msi_mantis_tcga', 'mmr_truncating', 'hp_hits']]
    md = [
        '# Do homopolymer mutations pile up in the same prostate tumors?',
        '',
        f'Generated by `scripts/catalog_cooccurrence.py`. Public prostate cancers from {len(STUDIES)} cBioPortal studies; '
        f'**{len(per)} distinct people** after merging the same man across studies '
        f'({len(smp)} sequenced samples). Homopolymer hit = a pure length change at one of our panel homopolymers '
        f'(`prostate_catalog_hits.tsv`), counted once per person and site.',
        '',
        '## In plain words',
        '',
        f'- **{int(hit.sum())} people ({hit.mean():.1%}) carry at least one homopolymer hit, {int(multi.sum())} carry two or more.**',
        f'- **Shuffle test:** if hits landed on random people, {np.median(null):.0f} people (95% range '
        f'{np.percentile(null, 2.5):.0f}–{np.percentile(null, 97.5):.0f}) would carry two or more. '
        f'Observed {obs}. p = {p_shuffle:.2g} ({B} shuffles).',
        f'- **Repair signs:** {int(per.repair_sign.sum())} people ({per.repair_sign.mean():.1%}) have MSI-high, a truncated '
        f'mismatch-repair gene or TMB ≥ {TMB_HIGH:g}. Among them {hit_rate_sign:.1%} carry a homopolymer hit, against '
        f'{hit_rate_rest:.1%} of everyone else (odds ratio {or_any:.1f}, Fisher p = {p_any:.2g}).',
        f'- **Without those people** the excess of multi-hit people is {"gone" if p_r >= 0.05 else "still there"}: '
        f'observed {obs_r}, chance median {np.median(null_r):.0f} (95% range {np.percentile(null_r, 2.5):.0f}–'
        f'{np.percentile(null_r, 97.5):.0f}), p = {p_r:.2g}.',
        '',
        '## Repair signs by number of homopolymer sites hit',
        '',
        md_table(tab),
        '',
        f'People with a hit vs none, TMB: Mann–Whitney p = {p_tmb:.2g}. Among people with a hit, repair sign in 2+ vs 1: '
        f'odds ratio {or_multi:.1f}, Fisher p = {p_multi:.2g}.',
        '',
        '## The 10 most frequent sites: how many carriers have a repair sign',
        '',
        md_table(site_tab),
        '',
        '## People with two or more homopolymer sites hit',
        '',
        md_table(multi_tab.reset_index()),
        '',
        '## Rules and limits',
        '',
        f'- MSI-high: MSK MSIsensor score ≥ {MSK_MSI_H:g} (prad_mcspc_mskcc_2020 only); TCGA MANTIS ≥ {MANTIS_MSI_H:g}. '
        f'The other studies have no MSI score; MSI was measured for {int(per.msi_measured.sum())} people.',
        f'- Truncating = {", ".join(sorted(TRUNC))} in {", ".join(MMR)} (somatic calls as published).',
        f'- High TMB = ≥ {TMB_HIGH:g} nonsynonymous mutations per Mb, the highest value over a person\'s samples. '
        'TMB is partly circular (the hits are mutations too) but a few hits do not reach 10/Mb on their own.',
        '- The shuffle gives every sequenced person the same chance of a hit. Studies used different assays '
        '(exome, genome, MSK-IMPACT panel); all cover our 50 genes, but depth differs.',
        '- SU2C samples without a P1000 match are kept as their own person; a few may still be duplicates.',
        '- Only our ~450 panel homopolymers are counted, so most of a tumor\'s homopolymer mutations are not seen.',
        '',
    ]
    (RES / 'catalog_cooccurrence_report.md').write_text('\n'.join(md))
    print('\n'.join(md[6:13]))


if __name__ == '__main__':
    main()
