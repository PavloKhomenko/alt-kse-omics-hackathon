"""Public prostate cancer indels at panel homopolymers -> results/prostate_catalog_hits.tsv, prostate_catalog_studies.tsv

Usage: python scripts/fetch_prostate_catalog.py        (needs internet; run once, the output is committed)

Why: all our tumors are prostate cancer, so an allele seen in many of them could be a recurrent prostate cancer mutation
rather than a machine error. Large prostate cancer studies sequenced on Illumina (different chemistry, no Ion Torrent
homopolymer problem) tell us how often each homopolymer indel really occurs in this cancer.

Source: cBioPortal public API, hg19 studies. Only gene names are sent. For every insertion or deletion in a panel gene
that touches a panel homopolymer (run +- one flanking base) one row is written; `pure` marks indels that only add or
remove the run's own base (a true homopolymer length change).
"""
import json
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
API = 'https://www.cbioportal.org/api'
STUDIES = ['prad_tcga_pan_can_atlas_2018', 'prad_p1000', 'prad_su2c_2019', 'prad_msk_stopsack_2021',
           'prad_cpcg_2017', 'prad_mcspc_mskcc_2020']


def call(path, body=None):
    req = urllib.request.Request(API + path, data=None if body is None else json.dumps(body).encode(),
                                 headers={'Content-Type': 'application/json', 'Accept': 'application/json'},
                                 method='GET' if body is None else 'POST')
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.load(r)


def match(sites, indels):
    """Indels touching each run (1-based run = start+1..end, plus one flanking base on each side)."""
    rows = []
    for s in sites.itertuples():
        x = indels[(indels.chrom == s.chrom) & (indels.pos_start <= s.end + 1) & (indels.pos_end >= s.start)]
        for y in x.itertuples():
            seq = (y.ref if y.type == 'DEL' else y.alt).replace('-', '')
            pure = len(seq) > 0 and set(seq) == {s.base}
            delta = (len(seq) if y.type == 'INS' else -len(seq)) if pure else 0
            rows.append({'chrom': s.chrom, 'start': s.start, 'end': s.end, 'gene': s.gene, 'base': s.base,
                         'ref_length': s.ref_length, 'length': s.ref_length + delta if pure else pd.NA,
                         'study': y.study, 'patient': y.patient, 'sample': y.sample, 'type': y.type, 'seq': seq,
                         'pure': pure, 'protein': y.protein, 'vaf': y.vaf})
    return pd.DataFrame(rows)


def selfcheck():
    sites = pd.DataFrame({'chrom': ['chr5'], 'start': [112175951], 'end': [112175957], 'gene': ['APC'], 'base': ['A'],
                          'ref_length': [6]})
    ind = pd.DataFrame({'study': 's', 'patient': ['p1', 'p2', 'p3'], 'sample': ['a', 'b', 'c'], 'chrom': 'chr5',
                        'pos_start': [112175957, 112175952, 112175990], 'pos_end': [112175958, 112175952, 112175990],
                        'ref': ['-', 'A', 'G'], 'alt': ['A', '-', '-'], 'type': ['INS', 'DEL', 'DEL'],
                        'protein': '', 'vaf': 0.3})
    m = match(sites, ind)
    assert list(m.patient) == ['p1', 'p2'] and list(m.length) == [7, 5] and m.pure.all()


def vaf(x):
    alt, ref = x.get('tumorAltCount'), x.get('tumorRefCount')
    return alt / (alt + ref) if alt is not None and ref is not None and alt >= 0 and ref >= 0 and alt + ref > 0 else None


if __name__ == '__main__':
    selfcheck()
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t', keep_default_na=False)
    sites = qc[['chrom', 'start', 'end', 'gene', 'base', 'ref_length']]
    genes = sorted(sites.gene.unique())
    ids = [g['entrezGeneId'] for g in call('/genes/fetch?geneIdType=HUGO_GENE_SYMBOL', genes)]
    rows, studies = [], []
    for st in STUDIES:
        meta = call(f'/studies/{st}')
        assert meta['referenceGenome'] == 'hg19', st
        sl = f'{st}_sequenced'
        try:
            n = len(call(f'/sample-lists/{sl}/sample-ids'))
        except Exception:
            sl = f'{st}_all'
            n = len(call(f'/sample-lists/{sl}/sample-ids'))
        muts = call(f'/molecular-profiles/{st}_mutations/mutations/fetch?projection=DETAILED',
                    {'entrezGeneIds': ids, 'sampleListId': sl})
        studies.append({'study': st, 'name': meta['name'], 'sequenced_samples': n, 'mutations_in_panel_genes': len(muts)})
        rows += [{'study': st, 'patient': x['patientId'], 'sample': x['sampleId'], 'chrom': 'chr' + str(x['chr']),
                  'pos_start': x['startPosition'], 'pos_end': x['endPosition'], 'ref': x['referenceAllele'] or '',
                  'alt': x['variantAllele'] or '', 'type': x.get('variantType'), 'protein': x.get('proteinChange'),
                  'vaf': vaf(x)} for x in muts if x.get('variantType') in ('INS', 'DEL')]
        print(st, n, 'samples', len(muts), 'mutations')
    hits = match(sites, pd.DataFrame(rows))
    hits = hits.sort_values(['chrom', 'start', 'study', 'patient', 'type', 'seq']).reset_index(drop=True)
    hits.to_csv(RES / 'prostate_catalog_hits.tsv', sep='\t', index=False, float_format='%.4f')
    pd.DataFrame(studies).to_csv(RES / 'prostate_catalog_studies.tsv', sep='\t', index=False)
    print(f'{len(hits)} indels at panel homopolymers, {int(hits.pure.sum())} pure length changes')
