"""ClinVar records for our non-noise homopolymer calls -> results/clinvar_hits.tsv

Usage: python scripts/fetch_clinvar.py        (needs internet; run once, the output is committed)

For every allele in results/hp_cohort_outliers.tsv that is not labelled noise, ClinVar (NCBI E-utilities) is searched
by GRCh37 position over the run, and a record is kept only if it is the same change: its GRCh37 location touches the
run and its SPDI turns a run of our base into a run longer (or shorter) by exactly our delta.
Sent to NCBI: chromosome and positions only.
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'


def get(path, **params):
    url = f'{EUTILS}/{path}?' + urllib.parse.urlencode({**params, 'retmode': 'json'})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                time.sleep(0.4)  # NCBI: at most 3 requests per second without a key
                return json.load(r)
        except Exception:
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(url)


def same_change(spdi, base, delta):
    """SPDI 'acc:pos:REF:ALT' is a pure run length change of `base` by `delta`."""
    try:
        _, _, ref, alt = spdi.split(':')
    except (AttributeError, ValueError):
        return False
    seq = ref + alt
    return bool(seq) and set(seq) == {base} and len(alt) - len(ref) == delta


def selfcheck():
    assert same_change('NC_000010.11:87961054:AAAAAA:AAAAAAA', 'A', 1)
    assert not same_change('NC_000010.11:87961054:AAAAAA:AAAAA', 'A', 1)
    assert same_change('NC_000010.11:87961054:AAAAAA:AAAAA', 'A', -1)
    assert not same_change('NC_000010.11:87961054:AAAAAA:AAAGAAA', 'A', 1)
    assert not same_change(None, 'A', 1)


def main():
    selfcheck()
    out = pd.read_csv(RES / 'hp_cohort_outliers.tsv', sep='\t', keep_default_na=False)
    calls = out[out.label != 'noise']
    rows = []
    for site, x in calls.groupby(['chrom', 'start', 'end', 'base']):
        chrom, start, end, base = site
        ids = get('esearch.fcgi', db='clinvar', term=f'{chrom.removeprefix("chr")}[chr] AND {start}:{end + 1}[chrpos37]',
                  retmax=200)['esearchresult']['idlist']
        recs = []
        if ids:
            res = get('esummary.fcgi', db='clinvar', id=','.join(ids))['result']
            for u in res['uids']:
                r = res[u]
                for v in r.get('variation_set', []):
                    loc = [l for l in v.get('variation_loc', []) if l.get('assembly_name') == 'GRCh37']
                    if not loc or not (start <= int(loc[0]['start']) <= end + 1):
                        continue
                    g = r.get('germline_classification') or {}
                    recs.append({'clinvar_id': u, 'spdi': v.get('canonical_spdi'), 'title': r.get('title'),
                                 'germline_classification': g.get('description'),
                                 'review_status': g.get('review_status'),
                                 'conditions': '; '.join(t.get('trait_name', '') for t in (g.get('trait_set') or [])),
                                 'somatic_oncogenicity': (r.get('oncogenicity_classification') or {}).get('description')})
        for c in x.itertuples():
            hit = [r for r in recs if same_change(r['spdi'], base, int(c.delta))]
            base_row = {'group': c.group, 'sample': c.sample, 'gene': c.gene, 'position': c.position, 'run': c.run,
                        'delta': c.delta, 'label': c.label, 'confidence': c.confidence, 'af': c.af,
                        'clinvar_records_at_run': len(recs)}
            rows += [{**base_row, **h} for h in hit] or [{**base_row, 'clinvar_id': '', 'title': 'no matching record'}]
        print(chrom, start, len(recs), 'records,', sum(same_change(r['spdi'], base, int(d)) for r in recs
                                                    for d in x.delta.unique()), 'matching')
    t = pd.DataFrame(rows)
    t.to_csv(RES / 'clinvar_hits.tsv', sep='\t', index=False)
    print(t[t.clinvar_id != ''][['sample', 'gene', 'run', 'delta', 'label', 'clinvar_id', 'title',
                                 'germline_classification', 'somatic_oncogenicity']].to_string(index=False))


if __name__ == '__main__':
    main()
