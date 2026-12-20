"""Needlestack (independent published caller) vs our two-cohort rules at panel homopolymers
-> results/needlestack_comparison.tsv, results/needlestack_report.md

Usage: python scripts/needlestack_compare.py      (reads results/needlestack/{tumor,blood}.vcf.gz; see
                                                    scripts/run_needlestack.sh for how they were made)

Needlestack v2.0.0 (Delhomme et al. 2020) fits, at every position and allele, a robust negative binomial regression of
alternative read counts on depth across all samples of a cohort, and scores each sample's excess on a Phred scale
(QVAL, call at >= 65). It is the published form of our idea: each sample against its own cohort. It was run once per
cohort, never pooling tumor and blood, with base-quality filtering and BAQ off (-B -Q 0): Ion Torrent gives low base
qualities to inserted homopolymer bases, and with the default filters Needlestack does not see the 52% PTEN insertion
in VP_4251 at all (it is called at 50% with QVAL 1000 once they are off).

Each Needlestack indel call that is a pure length change of a panel homopolymer is matched to the same sample x
site x length in our data: allele fraction, robust z against the cohort, strand test, and the two-cohort label.
"""
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from cohort_stats import allele_grid, depth_table
from two_cohort_rules import KEY, SITE, robust_z

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
VCF = {g: RES / 'needlestack' / f'{g}.vcf.gz' for g in ['tumor', 'blood']}
QVAL_MIN = 65


def parse_vcf(path):
    """One row per sample x ALT allele with QVAL >= QVAL_MIN."""
    rows, samples = [], None
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('##'):
                continue
            f = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                samples = f[9:]
                continue
            keys = f[8].split(':')
            for s, v in zip(samples, f[9:]):
                d = dict(zip(keys, v.split(':')))
                q = d.get('QVAL', '.')
                if q == '.':
                    continue
                for i, alt in enumerate(f[4].split(',')):
                    qi = q.split(',')[i]
                    if qi == '.' or float(qi) < QVAL_MIN:
                        continue
                    rows.append({'chrom': f[0], 'pos': int(f[1]), 'ref': f[3], 'alt': alt, 'record_filter': f[6],
                                 'sample': s, 'ft': d.get('FT'), 'qval': float(qi),
                                 'ns_af': float(d['AF'].split(',')[i]), 'ns_ao': int(d['AO'].split(',')[i]),
                                 'ns_dp': int(d['DP']), 'ns_sb': d.get('SB')})
    return pd.DataFrame(rows)


def to_length_allele(calls, sites):
    """Keep indels that add or remove only the run's base right after its anchor; give the new run length."""
    s = sites.assign(pos=sites.start)          # 1-based anchor = 0-based run start
    m = calls.merge(s, on=['chrom', 'pos'])
    ins = (m.ref.str.len() == 1) & (m.alt.str.len() > 1)
    dele = (m.ref.str.len() > 1) & (m.alt.str.len() == 1)
    seq = np.where(ins, m.alt.str[1:], np.where(dele, m.ref.str[1:], ''))
    pure = np.array([len(x) > 0 and set(x) == {b} for x, b in zip(seq, m.base)], dtype=bool)
    m = m[(ins | dele) & pure].copy()
    k = np.where(m.ref.str.len() == 1, m.alt.str.len() - 1, -(m.ref.str.len() - 1))
    m['length'] = m.ref_length + k
    return m.rename(columns={'ref': 'vcf_ref', 'alt': 'vcf_alt'})


def selfcheck():
    sites = pd.DataFrame({'chrom': 'chr10', 'start': [89720811], 'end': [89720817], 'base': 'A', 'ref_length': [6],
                          'gene': 'PTEN'})
    calls = pd.DataFrame({'chrom': 'chr10', 'pos': [89720811, 89720811, 89720811, 89720811],
                          'ref': ['C', 'C', 'CAA', 'C'], 'alt': ['CA', 'CAA', 'C', 'T']})
    m = to_length_allele(calls, sites)
    assert m.length.tolist() == [7, 8, 4]


if __name__ == '__main__':
    selfcheck()
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t', keep_default_na=False)
    sites = qc[[*SITE, 'gene', 'base', 'ref_length', 'status']]
    counts = pd.read_csv(RES / 'hp_length_counts.tsv', sep='\t')
    filt = pd.read_csv(RES / 'hp_read_filter.tsv', sep='\t')
    g = robust_z(allele_grid(counts, depth_table(filt)))
    sb = pd.read_csv(RES / 'hp_strand_bias.tsv', sep='\t', keep_default_na=False, low_memory=False).rename(
        columns={'alt_length': 'length', 'status': 'strand_status'})
    ours = pd.read_csv(RES / 'hp_cohort_outliers.tsv', sep='\t', keep_default_na=False)

    parts = []
    for grp, path in VCF.items():
        c = parse_vcf(path)
        parts.append((grp, len(c), to_length_allele(c, sites).assign(group=grp)))
    calls = pd.concat([m for _, _, m in parts], ignore_index=True)
    calls = calls.merge(g[['sample', 'group', *KEY, 'af', 'z', 'excess', 'alt', 'dp']], on=['sample', 'group', *KEY],
                        how='left')
    calls = calls.merge(sb[['sample', *KEY, 'strand_status']], on=['sample', *KEY], how='left')
    calls = calls.merge(ours[['sample', *KEY, 'label', 'confidence']], on=['sample', *KEY], how='left')
    calls['label'] = calls.label.fillna('not_an_outlier')
    calls['delta'] = calls.length - calls.ref_length
    calls = calls.sort_values(['group', 'sample', 'chrom', 'start', 'length'], ascending=[False, True, True, True, True])
    cols = ['group', 'sample', 'gene', *SITE, 'base', 'ref_length', 'length', 'delta', 'status', 'qval', 'ft',
            'ns_af', 'ns_ao', 'ns_dp', 'ns_sb', 'af', 'z', 'excess', 'alt', 'dp', 'strand_status', 'label', 'confidence']
    calls = calls[cols]
    for c in ['ns_af', 'af', 'z', 'excess']:
        calls[c] = calls[c].astype(float).round(4)
    calls.to_csv(RES / 'needlestack_comparison.tsv', sep='\t', index=False)

    fmt = lambda v: f'{v:.3g}' if isinstance(v, float) else str(v)
    tab = lambda d: '\n'.join(['| ' + ' | '.join(d.columns) + ' |', '|' + '---|' * len(d.columns)] +
                              ['| ' + ' | '.join(fmt(v) for v in r) + ' |' for r in d.itertuples(index=False)])
    summ = []
    for grp, n_all, _ in parts:
        x = calls[calls.group == grp]
        summ.append({'cohort': grp, 'all_calls': n_all, 'homopolymer_length_calls': len(x),
                     'samples_with_calls': x['sample'].nunique(), 'needlestack_PASS': int((x.ft == 'PASS').sum()),
                     'needlestack_StrandBias': int((x.ft == 'StrandBias').sum())})
    key = ['sample', *KEY]
    missed = ours[ours.label != 'noise'].merge(calls[key].assign(_ns=1), on=key, how='left')
    missed = missed[missed._ns.isna()]
    L = ['# Needlestack vs two-cohort rules at panel homopolymers', '',
         'Generated by `scripts/needlestack_compare.py` from Needlestack v2.0.0 run per cohort with `-B -Q 0` '
         f'(`scripts/run_needlestack.sh`). Calls: sample × allele with QVAL ≥ {QVAL_MIN}.', '',
         '## Summary', '',
         f'- Allele fractions agree: Needlestack vs our counts, correlation {calls[["ns_af", "af"]].corr().iloc[0, 1]:.3f}, '
         f'median difference {(calls.ns_af - calls.af).abs().median():.3f}.',
         f'- {int((calls.strand_status == "strand_biased").sum())} of {len(calls)} Needlestack homopolymer calls are '
         f'strand-biased by our Fisher test; Needlestack\'s own strand filter flags {int((calls.ft == "StrandBias").sum())}.',
         f'- Barcode IonXpress_018 (B340, VP_3434) carries {int(calls["sample"].str.contains("IonXpress_018").sum())} '
         f'of {len(calls)} calls.',
         f'- Calls on balanced or untestable strands: {int((calls.strand_status != "strand_biased").sum())}.', '',
         '## Calls per cohort', '', tab(pd.DataFrame(summ)), '',
         '## How our rules label the same sample × allele', '',
         tab(calls.groupby(['group', 'ft', 'label']).size().rename('calls').reset_index()), '',
         '## Our non-noise outliers that Needlestack does not call', '',
         tab(missed[['group', 'sample', 'gene', 'position', 'run', 'delta', 'label', 'af', 'z', 'strand_status']])
         if len(missed) else 'None: every non-noise outlier is also a Needlestack call.', '',
         '## All homopolymer calls', '',
         tab(calls[['group', 'sample', 'gene', 'start', 'base', 'ref_length', 'delta', 'qval', 'ft', 'ns_af', 'af',
                    'z', 'strand_status', 'label']]), '']
    (RES / 'needlestack_report.md').write_text('\n'.join(L))
    print('\n'.join(L[:16]))
