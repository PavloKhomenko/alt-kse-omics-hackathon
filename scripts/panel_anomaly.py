"""Grouped exploratory anomaly scoring without fitting on classifier labels."""
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import LocalOutlierFactor
from sklearn.preprocessing import RobustScaler

from panel_read_ml import RES, KEY, save

ALLELE = KEY+['length']
ID = ['sample', *ALLELE]


def split(samples):
    # Keep the two pairs with similar filenames together as a conservative guard.
    return samples.str.extract(r'IonXpress_(\d+)', expand=False).astype(int).replace({26:25, 29:28}) % 5


def background(train, depths):
    # No allele row at a callable locus means zero supporting reads.
    controls = depths.groupby(KEY).size().rename('controls')
    observed = train.groupby(ALLELE).agg(count=('af','size'), total=('af','sum'),
                                        f=('af_f','sum'), r=('af_r','sum'))
    return controls, observed


def features(df, reference, training=False):
    controls, observed = reference
    d = df.join(controls, on=KEY).join(observed, on=ALLELE)
    if training:
        # Exclude the training row itself from its reference group as well.
        d['controls'] -= 1
        d['count'] -= 1
        for dest, src in [('total','af'), ('f','af_f'), ('r','af_r')]:
            d[dest] -= d[src]
    d = d[d.controls >= 10].copy()
    for col in ('count','total','f','r'):
        d[col] = d[col].fillna(0)/d.controls
    d['excess'] = d.af-d.total
    d['balanced'] = np.minimum(d.af_f-d.f, d.af_r-d.r)
    d['z'] = d.excess/np.sqrt((d.total+.001)*(1-d.total+.001)/d.dp+.005**2)
    return d


def design(d):
    return np.column_stack([np.log1p(d.af*1000), np.log1p(d.alt), np.log(d.dp),
                            np.log1p(d.total*1000), d['count'], np.arcsinh(d.z),
                            np.arcsinh(100*d.balanced), np.arcsinh(100*d.excess),
                            np.log1p(100*abs(d.af_f-d.af_r)), d.length-d.ref_length,
                            d.ref_length, d.read_loss])


def anomaly_scores(g, depth):
    pieces = []
    for fold in sorted(g.fold.unique()):
        train = g[g.fold != fold]
        test = g[g.fold == fold]
        ref = background(train, depth[depth.fold != fold])
        # Fit and score against the same fixed control panel. Fit uses no held-out samples.
        fit = features(train[train.alt >= 3], ref, training=True)
        check = features(test[test.alt >= 3], ref)
        scaler = RobustScaler().fit(design(fit))
        x, y = scaler.transform(design(fit)), scaler.transform(design(check))
        for name, model in [('isolation', IsolationForest(n_estimators=150, random_state=2026)),
                            ('lof', LocalOutlierFactor(n_neighbors=30, novelty=True))]:
            model.fit(x)
            check[name] = -model.score_samples(y)
        # Dzvinka's cluster-local alternative, refit on each training split.
        groups = KMeans(n_clusters=3, n_init=10, random_state=2026).fit(x)
        assigned = groups.predict(y)
        for i in range(3):
            model = IsolationForest(n_estimators=150, random_state=2026).fit(x[groups.labels_ == i])
            if (assigned == i).any():
                check.loc[assigned == i, 'local_if'] = -model.score_samples(y[assigned == i])
        pieces.append(check)
    return pd.concat(pieces)


def main():
    raw = pd.read_table(RES/'hp_variant_classification.tsv', low_memory=False)
    d = raw.query("status=='usable' and dp_f>=25 and dp_r>=25").copy()
    d['fold'] = split(d['sample'])
    filt = pd.read_table(RES/'hp_read_filter.tsv')
    depth = filt.groupby(['group','sample',*KEY]).agg(min_dp=('n_counted','min'),
                total_dp=('n_counted','sum'), eligible=('n_eligible','sum')).reset_index()
    depth = depth[depth.min_dp >= 25].copy()
    depth['fold'] = split(depth['sample'])
    depth['read_loss'] = 1-depth.total_dp/depth.eligible
    d = d.merge(depth[['sample', *KEY, 'read_loss']], validate='m:1')
    pieces = []
    for group, t in d.groupby('group'):
        scores = anomaly_scores(t, depth[depth.group == group])
        for field in ['isolation','lof','balanced','z','local_if']:
            scores[field+'_rank'] = scores[field].rank(ascending=False, method='min')
        pieces.append(scores)
    cols = ['group', *ID, 'gene','ref_length','fold','alt','dp','af','af_f','af_r','total',
            'controls','excess','balanced','z','isolation','lof','isolation_rank','lof_rank',
            'balanced_rank','z_rank','local_if','local_if_rank','label']
    save(pd.concat(pieces)[cols], 'anomalies')


if __name__ == '__main__':
    main()
