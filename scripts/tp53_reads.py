"""Aggregate reconciled TP53 calls. Run tp53_extract.py first."""
from collections import defaultdict

import numpy as np
import pandas as pd

from tp53_extract import CACHE, OUT, REF, START, inputs, reconcile


def support(data):
    complete = (data['A'] >= 0) & (data['B'] >= 0) & (data['C'] >= 0)
    row = dict(region=len(complete), soft=(data["clip"] == 1).sum(), hard=(data["clip"] == 2).sum())
    for site in START:
        x = data[site]
        row[site] = (x >= 0).sum()
        row['loss_' + site] = (x == REF[site] - 1).sum()
    for a, b in ('AB', 'AC', 'BC'):
        mask = (data[a] >= 0) & (data[b] >= 0)
        row[a+b] = mask.sum()
        for site in ('G5', 'G6'):
            row[a+b+'_'+site] = (mask & (data[site] >= 0)).sum()
    row['ABC'] = complete.sum()
    for site in ('G5', 'G6'):
        row['ABC_' + site] = (complete & (data[site] >= 0)).sum()
    return row


def strands():
    jobs, alt, ext = inputs()
    samples = [(g, s) for _, g, s, _ in jobs]
    reconcile(samples, alt, ext)
    for group, sample in samples:
        with np.load(CACHE / (sample + '.npz')) as archive:
            data = dict(archive)
        for rev, st in enumerate('+-'):
            mask = data['reverse'] == rev
            yield dict(cohort=group, sample=sample, strand=st), {k: v[mask] for k, v in data.items()}


def save(name, df):
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / (name + '.tsv'), sep='\t', index=False, na_rep='NA', float_format='%.5f')


def position(data, site, rev, soft):
    x = data[site]
    use = (x >= 0) & (data['clip'] <= int(soft))
    starts = data['boundary'][use]
    offset = START[site] - starts if not rev else starts - START[site] - REF[site]
    query = data['d' + site][use]
    loss = x[use] == REF[site] - 1
    bins, counts = np.unique(offset // 10, return_counts=True)
    eligible = bins[counts >= 25]
    row = dict(site=site, mode='with_soft' if soft else 'unclipped', n=len(starts),
               losses=loss.sum(), distinct=len(np.unique(starts)), qualifying=len(eligible),
               bins=','.join(f'{b*10}:{n}' for b, n in zip(bins, counts)) or 'NA',
               query_median=np.median(query) if len(query) else None, delta=None)
    row.update({f"{label}_{stat}": None for label in ("near", "far") for stat in ("n", "loss", "ref", "query")})
    if len(eligible) >= 2:
        for label, b in [('near', eligible[0]), ('far', eligible[-1])]:
            mask = offset // 10 == b
            row[label + '_n'] = mask.sum()
            row[label + '_loss'] = loss[mask].sum()
            row[label + '_ref'] = np.median(offset[mask])
            row[label + '_query'] = np.median(query[mask])
        if row['far_ref'] - row['near_ref'] >= 10:
            row['delta'] = 100 * (row['far_loss']/row['far_n'] - row['near_loss']/row['near_n'])
    return row


def pair_counts(first, second):
    both = (first & second).sum()
    earlier = first.sum()
    later = second.sum()
    n = len(first)
    delta = None
    if min(earlier, n - earlier) >= 10:
        delta = 100 * (both / earlier - (later - both) / (n - earlier))
    return dict(n=n, both=both, earlier_only=earlier - both, later_only=later - both,
                neither=n - earlier - later + both, delta=delta,
                varies=int(0 < earlier < n and 0 < later < n),
                expected=earlier * later / n if n else None)


def paired(data, pair, mode):
    a, b = pair
    x, y = data[a], data[b]
    use = (x >= 0) & (y >= 0)
    if mode == 'triple':
        for site in 'ABC':
            use &= data[site] >= 0
    elif mode == 'q20':
        use &= (data['q'+a] >= 20) & (data['q'+b] >= 20)
    elif mode == 'unclipped':
        use &= data['clip'] == 0
    elif mode == 'strict':
        use &= np.isin(y, [REF[b] - 1, REF[b]])
    valid = use & np.isin(x, [REF[a] - 1, REF[a]])
    first = x[valid] == REF[a] - 1
    second = y[valid] == REF[b] - 1
    bins = data['boundary'][valid] // 10
    strata = []
    for start in np.unique(bins):
        m = bins == start
        strata.append(dict(start=start*10, **pair_counts(first[m], second[m])))
    row = pair_counts(first, second)
    expected = sum(t['expected'] for t in strata)
    supported = [t for t in strata if t['delta'] is not None]
    within = np.average([t['delta'] for t in supported], weights=[t['n'] for t in supported]) if supported else None
    row.update(within=within, supported_bins=len(supported), other_earlier=(use & ~valid).sum(), strata=len(strata),
               varying=sum(t['varies'] for t in strata), strat_expected=expected,
               excess_pp=100*(row['both']-expected)/len(first) if len(first) else None)
    return row, strata


def patterns(data):
    values = np.array([data[s] for s in 'ABC'])
    complete = values[:, (values >= 0).all(axis=0)]
    codes = np.array([4, 2, 1]) @ (complete == 3)
    return {'p'+format(i, '03b'): n for i, n in enumerate(np.bincount(codes, minlength=8))}


def summarize(df, keys, metrics):
    rng = np.random.default_rng(2026)
    rows = []
    for labels, group in df.groupby(['cohort', 'strand', *keys]):
        for metric in metrics:
            x = group[metric].dropna().to_numpy(dtype=float)
            low = high = None
            if len(x) >= 10:
                draws = rng.choice(x, (2000, len(x)))
                low, high = np.percentile(np.median(draws, axis=1), [2.5, 97.5])
            rows.append((*labels, metric, len(group), len(x), (x > 0).sum(),
                         np.median(x) if len(x) else None, low, high))
    return pd.DataFrame(rows, columns=['cohort', 'strand', *keys, 'metric', 'total', 'eligible',
                                       'positive', 'median', 'low', 'high'])


def main():
    tables = defaultdict(list)
    for key, data in strands():
        rev = key['strand'] == '-'
        for site in START:
            for soft in (False, True):
                tables['position'].append(key | position(data, site, rev, soft))
        tables['patterns'].append(key | patterns(data))
        for pair in [('A','B'), ('A','C'), ('B','C'), ('A','G5'), ('G5','B'), ('C','G6')]:
            ordered = pair[::-1] if rev else pair
            modes = ['all', 'triple', 'strict', 'unclipped', 'q20'] if set(pair) <= set('ABC') else ['all']
            for mode in modes:
                label = key | dict(pair='-'.join(ordered), mode=mode)
                row, strata = paired(data, ordered, mode)
                tables['pairs'].append(label | row)
                tables['starts'].extend(label | t for t in strata)
        tables['support'].append(key | support(data))
    pairs = pd.DataFrame(tables['pairs'])
    save('summary', summarize(pairs, ['pair', 'mode'], ['delta', 'within', 'excess_pp']))
    positions = pd.DataFrame(tables['position'])
    save('distance_summary', summarize(positions, ['site', 'mode'], ['delta', 'query_median']))
    for name, rows in tables.items():
        save(name, pd.DataFrame(rows))


if __name__ == '__main__':
    main()
