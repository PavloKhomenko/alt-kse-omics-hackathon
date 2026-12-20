"""Paired GIAB read-filter evaluation. Technical runs stay together by locus."""

import pandas as pd

from giab_neighbors import OUT

SITE = ['chrom', 'start']


def metrics(d):
    n = d.n.sum()
    keep = (n-d.flagged.sum()) or float("nan")
    expected = (d.losses*d.flagged/d.n).sum()
    return dict(targets=len(d.drop_duplicates(SITE)), strata=len(d), n=n, flagged=d.flagged.sum(),
                losses=d.losses.sum(), both=d.both.sum(), expected=expected, q_removed=d.q_removed.sum(),
                raw_pct=100*d.losses.sum()/n, neighbor_pct=100*(d.losses-d.both).sum()/keep,
                quality_pct=100*(d.losses-d.q_removed).sum()/keep,
                gain_pp=100*(d.both-d.q_removed).sum()/keep)


def evaluate(pairs):
    rows, loci = [], []
    for donor, group in pairs.query("truth == 'reference' and n >= 25").groupby('donor'):
        primary = group[group['rank'] == 1]
        for label, d in [('nearest', primary), ('all_pairs', group),
                         ('neighbor4', primary[primary.neighbor_length == 4]),
                         ('kept25', primary[primary.n-primary.flagged >= 25]),
                         ('forward', primary[primary.strand == '+']),
                         ('reverse', primary[primary.strand == '-'])]:
            if not d.empty:
                rows.append(dict(donor=donor, subset=label, **metrics(d)))
        for (ch, start), d in primary.groupby(SITE):
            loci.append(dict(donor=donor, chrom=ch, start=start, **metrics(d)))
    return pd.DataFrame(rows), pd.DataFrame(loci)


def checks(pairs):
    rows, positives = [], []
    nearest = pairs.query("rank == 1 and n >= 25")
    for donor, d in nearest.query("truth == 'reference'").groupby('donor'):
        stable = d[d.n-d.flagged >= 25]
        before = stable.losses/stable.n >= .10
        after = (stable.losses-stable.both)/(stable.n-stable.flagged) >= .10
        by_run = [metrics(run)['gain_pp'] for _, run in d.groupby('run')]
        omit = [metrics(d[d.chrom != ch])['gain_pp'] for ch in d.chrom.unique()]
        rows.append(dict(donor=donor, min_run_gain_pp=min(by_run), min_omit_gain_pp=min(omit),
                         below25=len(d)-len(stable), empty=(d.flagged == d.n).sum(),
                         retained_strata=len(stable), before10=before.sum(), after10=after.sum(),
                         down=(before & ~after).sum(), up=(~before & after).sum()))
    for key, d in nearest.query("truth != 'reference'").groupby(['donor', *SITE, 'length', 'truth']):
        positives.append(dict(zip(['donor', *SITE, 'length', 'truth'], key)) | metrics(d))
    return pd.DataFrame(rows), pd.DataFrame(positives)


def main():
    pairs = pd.read_table(OUT/'pairs.tsv')
    summary, loci = evaluate(pairs)
    audit, positives = checks(pairs)
    for name, df in [('summary', summary), ('loci', loci), ('checks', audit), ('positives', positives)]:
        df.to_csv(OUT/(name+'.tsv'), index=False, sep='\t', float_format='%.8f')
    print(summary.round(4).to_string(index=False))


if __name__ == '__main__':
    main()
