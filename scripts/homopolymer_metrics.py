"""Metrics on fixed held-out predictions, with amplicons as sampling units."""

import numpy as np
import pandas as pd

from giab_eval import paired_ci
from homopolymer_features import BLOCKS, KEY
from homopolymer_models import PERMUTATION_REPEATS, SEED, predict


def top_weights(values, k):
    boundary = np.sort(values)[-k]
    above, tied = values > boundary, values == boundary
    return above.astype(float) + tied * ((k - above.sum()) / tied.sum())


def scores(rows, target, prediction):
    pair = rows[[target, prediction]].dropna()
    observed, predicted = pair.to_numpy().T
    errors = predicted - observed
    ranks = pair.rank()
    rho = ranks.iloc[:, 0].corr(ranks.iloc[:, 1]) if (ranks.nunique() > 1).all() else np.nan
    recall = np.dot(top_weights(observed, 20), top_weights(predicted, 20)) / 20 if len(pair) >= 20 else np.nan
    return dict(n=len(pair), amplicons=rows.loc[pair.index, "amplicon"].nunique(),
                mae_pp=100 * np.abs(errors).mean() if len(pair) else np.nan,
                rmse_pp=100 * np.sqrt(np.square(errors).mean()) if len(pair) else np.nan,
                spearman=rho, recall_at_20=recall)


def strategy_scores(predictions, target, stratified=True):
    rows = []
    join_key = KEY + ["fold"]
    baseline = predictions.loc[predictions.strategy.eq("baseline"), join_key + ["prediction"]]
    groupings = ("fold", "ref_length") if stratified else ()
    for strategy, part in predictions.groupby("strategy", sort=False):
        if part.duplicated(join_key).any() or len(part) != len(baseline):
            raise ValueError(f"Incomplete or repeated predictions for {strategy}")
        part = part.merge(baseline.rename(columns={"prediction": "baseline"}),
                          on=join_key, validate="one_to_one")
        if len(part) != len(baseline):
            raise ValueError(f"Predictions differ from baseline sites for {strategy}")
        subsets = [("pooled", "all", part)]
        for grouping in groupings:
            subsets.extend((grouping, level, subset) for level, subset in part.groupby(grouping))
        for stratum, level, subset in subsets:
            values = scores(subset, target, "prediction")
            loss_delta = 100 * ((subset.prediction - subset[target]).abs()
                                - (subset.baseline - subset[target]).abs()).mean()
            low, high = paired_ci(subset, target)
            rows.append(dict(target=target, strategy=strategy, stratum=stratum, level=level,
                             **values, mae_delta_pp=loss_delta, ci_low_pp=low, ci_high_pp=high))
    return pd.DataFrame(rows)


def permutation_importance(model, test, fold):
    """Jointly permute each block's unencoded columns on the held-out fold."""
    rng = np.random.default_rng(SEED + fold)
    observed = test.tumor.to_numpy()
    original, _ = predict(model, test)
    original_mae = np.abs(observed - original).mean()
    rows = []
    for block, columns in BLOCKS.items():
        changes = []
        for repeat in range(PERMUTATION_REPEATS):
            permuted = test.copy()
            shuffled = rng.permutation(len(test))
            permuted[list(columns)] = test[list(columns)].iloc[shuffled].to_numpy()
            values, _ = predict(model, permuted)
            delta = 100 * (np.abs(observed - values).mean() - original_mae)
            changes.append(delta)
            rows.append(dict(fold=fold, block=block, repeat=repeat, n=len(test), mae_delta_pp=delta))
    return pd.DataFrame(rows)
