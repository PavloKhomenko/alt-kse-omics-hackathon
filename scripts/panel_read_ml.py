"""HG002 to HG003 transfer with disjoint chromosomes and a positive-control audit."""
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, brier_score_loss

from giab_neighbors import quality_removed, pilot
from panel_read_data import CACHE, BASE, CONTEXT, FIELDS
from hg003 import RUNS

RES = pilot.ROOT/'results'
OUT = RES/'panel_ml'
KEY = ['chrom', 'start']
FULL = BASE + CONTEXT


def save(df, name):
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT/(name+'.tsv'), sep='\t', index=False, na_rep='NA', float_format='%.9g')


def fit(train, features):
    if train.variant.any() or 'loss' in features:
        raise ValueError('Training requires reference targets and pre-outcome features')
    model = HistGradientBoostingClassifier(max_iter=70, max_leaf_nodes=15, min_samples_leaf=100,
                                          early_stopping=False, random_state=2026)
    return model.fit(train[features], train.loss)


def folds(train, test):
    for fold in range(5):
        yield train.index[(train.chrom % 5 != fold) & (train.variant == 0)], test.index[test.chrom % 5 == fold]


def score_reads():
    frames = []
    for file in sorted(CACHE.glob('SRR*.npy')):
        d = pd.DataFrame(np.load(file), columns=KEY+['variant', *FIELDS])
        frames.append(d.assign(run=file.stem))
    data = pd.concat(frames, ignore_index=True)
    if data.run.nunique() != 8:
        raise ValueError('Expected eight runs')
    train = data[~data.run.isin(RUNS) & data.variant.eq(0)]
    test = data[data.run.isin(RUNS) | data.variant.eq(1)].copy()
    test['quality'] = -test.flank_q
    for tr, te in folds(train, test):
        for name, cols in [('base', BASE), ('context', FULL[:-1]), ('full', FULL)]:
            model = fit(train.loc[tr], cols)
            test.loc[te, name] = model.predict_proba(test.loc[te, cols])[:, 1]
    rows = []
    for (run, variant), g in test.groupby(['run', 'variant']):
        strata = list(g.groupby([*KEY, 'reverse']))
        for name in ['quality', 'base', 'context', 'full']:
            removed = 0.
            k = 0
            for _, t in strata:
                budget = len(t)//10
                k += budget
                removed += quality_removed(-t[name].to_numpy(), t.loss.to_numpy().astype(bool), budget)
            rows.append(dict(run=run, variant=variant, strategy=name, n=len(g), losses=g.loss.sum(),
                             ap=average_precision_score(g.loss, g[name]) if not variant else None,
                             brier=brier_score_loss(g.loss, g[name]) if name != 'quality' and not variant else None,
                             discarded=k, loss_removed=removed,
                             kept_pct=100*(g.loss.sum()-removed)/(len(g)-k)))
    save(pd.DataFrame(rows), 'reads')
    return train


def project_alt(train):
    model = fit(train, FULL)
    frames = []
    paths = sorted(CACHE.glob('IonXpress*.npy'))
    if len(paths) != 67:
        raise ValueError('Expected 67 local ALT arrays')
    for path in paths:
        d = pd.DataFrame(np.load(path), columns=KEY+FIELDS)
        d['risk'] = model.predict_proba(d[FULL])[:, 1]
        d['loss_risk'] = d.risk.where(d.loss == 1)
        t = d.groupby(KEY).agg(shared=('loss','size'), shared_loss=('loss','sum'),
                                risk=('risk','mean'), support_risk=('loss_risk','mean')).reset_index()
        t['chrom'] = 'chr'+t.chrom.astype(str)
        frames.append(t.assign(sample=path.stem))
    save(pd.concat(frames), 'alt_read_risk')


if __name__ == '__main__':
    project_alt(score_reads())
