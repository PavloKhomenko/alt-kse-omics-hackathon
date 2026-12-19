"""Exploratory ranking of unusually unstable ALT loci. No external training data."""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import GradientBoostingClassifier, GradientBoostingRegressor, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.utils.class_weight import compute_sample_weight

from homopolymer_features import (CATEGORICAL, GEOMETRY, SEQUENCE, baseline_prediction,
                                   median_map, training_features, verify_frozen_baseline)
from homopolymer_metrics import top_weights

RESULTS = Path(__file__).resolve().parents[1] / "results"
OUT = RESULTS / "unexpected"
SEED = 2026
SCENARIOS = {"short10": None, "excess05": .05, "excess08": .08, "excess10": .10}


def labels(train, test, threshold):
    if threshold is None:
        return train.tumor.to_numpy(), test.tumor.to_numpy(), .10
    medians = median_map(train)
    return (*(part.tumor.to_numpy() - baseline_prediction(part.ref_length, medians)[0]
              for part in (train, test)), threshold)


def models():
    return {
        "logistic": LogisticRegression(max_iter=1000, **(
            {"alpha": 10} if "alpha" in LogisticRegression().get_params() else {"C": .1})),
        "forest": RandomForestClassifier(n_estimators=300, min_samples_leaf=4, random_state=SEED),
        "boost": GradientBoostingClassifier(n_estimators=80, max_depth=2, min_samples_leaf=5,
                                            learning_rate=.05, random_state=SEED),
        "q95": GradientBoostingRegressor(loss="quantile", alpha=.95, n_estimators=80,
                                         max_depth=2, min_samples_leaf=5, learning_rate=.05,
                                         random_state=SEED),
    }


def estimate(train, test, outcome, positive, columns, include=None):
    cats = [c for c in columns if c in CATEGORICAL]
    nums = [c for c in columns if c not in cats]
    transform = ColumnTransformer([
        ("bases", OneHotEncoder(handle_unknown="ignore", sparse_output=False), cats),
        ("numeric", StandardScaler(), nums),
    ])
    x = transform.fit_transform(train[list(columns)])
    z = transform.transform(test[list(columns)])
    weights = compute_sample_weight("balanced", positive)
    for name, estimator in models().items():
        if include is not None and name not in include:
            continue
        if name == "q95":
            yield name, estimator.fit(x, outcome).predict(z)
        elif np.unique(positive).size == 1:
            yield name, np.full(len(test), positive.mean())
        else:
            estimator.fit(x, positive, sample_weight=weights)
            yield name, estimator.predict_proba(z)[:, 1]


def evaluate_fold(train, test, threshold):
    if set(train.amplicon) & set(test.amplicon):
        raise ValueError("Amplicon overlap")
    y, observed, cutoff = labels(train, test, threshold)
    positive = y >= cutoff
    result = test[["chrom", "start", "end", "amplicon", "gene", "base", "ref_length", "fold", "tumor"]].copy()
    result["outcome"] = observed
    result["positive"] = observed >= cutoff
    result["constant"] = 0.
    if threshold is None:
        result["G_rule"] = test.base.eq("G").astype(float)
    # Empirical event rates with five pseudo-observations at the training prevalence.
    for name, fields in [("length_base", ["ref_length", "base"]), ("base_only", ["base"])]:
        groups = train.assign(hit=positive).groupby(fields).hit.agg(["sum", "size"])
        rate = (groups["sum"] + 5 * positive.mean()) / (groups["size"] + 5)
        result[name] = test.join(rate.rename("rate"), on=fields).rate.fillna(positive.mean())
    for block, columns in [("seq", SEQUENCE), ("panel", GEOMETRY)]:
        for name, scores in estimate(train, test, y, positive, columns):
            result[f"{name}_{block}"] = scores
    return result


def summarize(data, scores):
    hits = data.positive.to_numpy()
    scores = np.asarray(scores)
    weights = top_weights(scores, 20)
    fold_weights = np.zeros(len(data))
    for fold in range(5):
        mask = data.fold.to_numpy() == fold
        fold_weights[mask] = top_weights(scores[mask], 4)
    return dict(n=len(hits), positives=int(hits.sum()), positive_amplicons=data.loc[hits, "amplicon"].nunique(),
                ap=average_precision_score(hits, scores), hits20=weights @ hits,
                recall20=(weights @ hits)/hits.sum(), precision20=(weights @ hits)/20,
                hits4_per_fold=fold_weights @ hits)


def sensitivity(frame):
    """Post-hoc stability of the two leading short-run strategies under regrouping."""
    rows = []
    for seed in range(SEED, SEED + 20):
        cv = GroupKFold(n_splits=5, shuffle=True, random_state=seed)
        df = frame.loc[frame.ref_length.eq(4), ["amplicon", "gene", "chrom", "start", "tumor"]].copy()
        df["positive"] = df.tumor.ge(.10)
        for fold, (_, held) in enumerate(cv.split(frame, groups=frame.amplicon)):
            mask = df.amplicon.isin(frame.iloc[held].amplicon)
            train, test = frame.loc[df.index[~mask]], frame.loc[df.index[mask]]
            assert set(train.amplicon).isdisjoint(test.amplicon)
            df.loc[mask, "fold"] = fold
            y = train.tumor.to_numpy()
            for name, values in estimate(train, test, y, y >= .10, SEQUENCE, {"forest", "q95"}):
                df.loc[mask, name] = values
        for name in ("q95", "forest"):
            assert df[name].notna().all()
            weights = top_weights(df[name].to_numpy(), 20)
            for r in df.assign(inclusion=weights).loc[df.positive].itertuples():
                rows.append(dict(seed=seed, strategy=name+"_seq", chrom=r.chrom, start=r.start,
                                 gene=r.gene, fold=int(r.fold), inclusion20=r.inclusion))
    return pd.DataFrame(rows)


def main():
    frame = training_features(RESULTS / "warmup_homopolymers.tsv", RESULTS / "giab/folds.tsv")
    verify_frozen_baseline(frame)
    OUT.mkdir(exist_ok=True)
    metrics, outputs, cases = [], [], []
    for scenario, cutoff in SCENARIOS.items():
        subset = frame[frame.ref_length == 4] if cutoff is None else frame
        oof = pd.concat([evaluate_fold(subset[subset.fold != fold], test, cutoff)
                         for fold, test in subset.groupby("fold")]).sort_index()
        assert oof.index.equals(subset.index)
        for strategy in oof.loc[:, "constant":]:
            values = oof[strategy]
            metrics.append(dict(scenario=scenario, strategy=strategy, **summarize(oof, values)))
            if cutoff is None:
                cases.append(oof.loc[oof.positive, ["gene", "chrom", "start", "tumor", "fold"]].assign(
                    strategy=strategy, rank_first=values.rank(ascending=False, method="min").astype(int),
                    rank_last=values.rank(ascending=False, method="max").astype(int),
                    inclusion20=top_weights(values.to_numpy(), 20)[oof.positive.to_numpy()]))
        outputs.append(oof.assign(scenario=scenario))
    for name, table in [("scores", pd.concat(outputs)), ("metrics", pd.DataFrame(metrics)),
                        ("short_cases", pd.concat(cases))]:
        table.to_csv(OUT / f"{name}.tsv", sep="\t", index=False)
    sensitivity(frame).to_csv(OUT / "regrouping.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
