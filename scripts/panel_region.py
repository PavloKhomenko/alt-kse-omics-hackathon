"""Compare the frozen Hi-Q model with longer, orientation-normalized reference context."""
import re

import numpy as np
import pandas as pd
import pysam
from sklearn.metrics import average_precision_score

from homopolymer_metrics import top_weights
from panel_read_ml import RES, KEY, save
from recurrence_data import load_hg, load_alt
from recurrence_models import COMBINED, _fit_logistic
from count_homopolymer_lengths import FASTA


def oriented(seq):
    if len(seq) != 164 or seq[80:84] != seq[80]*4 or set(seq)-set('ACGT'):
        raise ValueError('Expected 80 bases around a four-mer')
    if seq[80] in 'GT':
        seq = seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
    features = {}
    for side, flank in [('before', seq[:80][::-1]), ('after', seq[84:])]:
        repeats = list(re.finditer(r'([ACGT])\1{3,}', flank))
        features[side+'_n'] = len(repeats)
        features[side+'_distance'] = repeats[0].start() if repeats else 81
        features[side+'_size'] = len(repeats[0][0]) if repeats else 0
        features[side+'_same'] = sum(m[1] == seq[80] for m in repeats)
        features[side+'_gc25'] = sum(b in 'GC' for b in flank[:25])
    return features


def extend(d, fa):
    rows = [oriented(fa.fetch(t.chrom, t.start-80, t.end+80).upper()) for t in d.itertuples()]
    return d.join(pd.DataFrame(rows, index=d.index)), tuple(rows[0])


def measure(d, name, target, models=('combined','extended')):
    valid = d.dropna(subset=[target])
    for model in models:
        y, score = valid[target].to_numpy(), valid[model].to_numpy()
        yield dict(panel=name, model=model, n=len(y), positives=y.sum(),
                   ap=average_precision_score(y, score), hits20=top_weights(score, 20) @ y)


def alt_geometry(alt, extra):
    folds = pd.read_table(RES/'unexpected/scores.tsv').query("scenario == 'short10'")
    panel = pd.read_table(FASTA.parent/'OncoPanel_Hotspot_210_Designed.bed', skiprows=1,
                          header=None, usecols=[0,1,2,3], names=['chrom','left','right','amplicon'])
    d = alt.merge(folds[KEY+['fold','amplicon']], validate='1:1').merge(
        panel, on=['chrom','amplicon'], validate='m:1')
    if len(d) != len(alt) or d.groupby('amplicon').fold.nunique().max() != 1:
        raise ValueError('ALT folds changed')
    d['offset_left'] = d.start-d.left
    d['offset_right'] = d.right-d.end
    d['nearest'] = d[['offset_left','offset_right']].min(axis=1)
    geo = ('offset_left','offset_right','nearest')
    for fold in d.fold.unique():
        test = d.fold == fold
        for name, cols in [('combined', COMBINED), ('extended', COMBINED+extra),
                           ('with_geometry', COMBINED+extra+geo)]:
            model = _fit_logistic(d[~test], d.loc[~test,'positive'], cols)
            d.loc[test, name] = model.predict_proba(d.loc[test, list(cols)])[:,1]
    save(d[KEY+['amplicon','fold','positive','combined','extended','with_geometry']], 'geometry')
    return list(measure(d, 'ALT_grouped', 'positive', ['combined','extended','with_geometry']))


def main():
    with pysam.FastaFile(str(FASTA)) as fa:
        hg, extra = extend(load_hg(), fa)
        alt, _ = extend(load_alt(), fa)
    hg = hg.merge(pd.read_table(RES/'hg003/loci.tsv')[KEY+['hg002_recurrent','hg003_recurrent','matched','combined']],
                  validate='1:1')
    alt = alt.merge(pd.read_table(RES/'recurrence/alt_scores.tsv')[KEY+['combined','positive']], validate='1:1')
    train = hg.hg002_recurrent.notna()
    for chrom in hg.chrom.unique():
        test = hg.chrom == chrom
        tr = hg.loc[train & ~test]
        for label, cols in [('check', COMBINED), ('extended', COMBINED+extra)]:
            model = _fit_logistic(tr, tr.hg002_recurrent, cols)
            hg.loc[test, label] = model.predict_proba(hg.loc[test, list(cols)])[:,1]
    if not np.allclose(hg.check, hg.combined, atol=.0001):
        raise ValueError('Frozen scores disagree')
    for label, cols in [('check', COMBINED), ('extended', COMBINED+extra)]:
        model = _fit_logistic(hg[train], hg.loc[train, 'hg002_recurrent'], cols)
        alt[label] = model.predict_proba(alt[list(cols)])[:,1]
    if not np.allclose(alt.check, alt.combined, atol=.0001):
        raise ValueError('Frozen ALT transfer disagrees')
    ext = pd.read_table(RES/'prjeb20222/full_ranking_loci.tsv')
    ext = ext.merge(alt[KEY+['extended']], validate='1:1')
    rows = [*measure(hg, 'HG002', 'hg002_recurrent'),
            *measure(hg[hg.matched], 'HG003', 'hg003_recurrent'),
            *measure(alt, 'ALT', 'positive'), *measure(ext, 'PRJEB20222', 'positive')]
    rows.extend(alt_geometry(alt, extra))
    save(pd.DataFrame(rows), 'regions')
    save(alt[KEY+['combined','extended','positive']], 'alt_regions')
    save(hg[KEY+['combined','extended','hg002_recurrent','hg003_recurrent','matched']], 'giab_regions')


if __name__ == '__main__':
    main()
