"""Nested ALT model fitting with grouped splits and fold-local transforms."""

from dataclasses import asdict, dataclass
from itertools import product

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from homopolymer_features import (
    CATEGORICAL, FEATURES, KEY, allowed_columns, baseline_prediction, median_map,
)

SEED = 2026
INNER_FOLDS = 3
PERMUTATION_REPEATS = 20
BOOTSTRAP_DRAWS = 1000
DESIGN = {
    "ridge": (1, 10),
    "random_forest": (3, 10),
    "gradient_boosting": (1, 2),
}
FOREST_TREES = 200
BOOSTING_STAGES = 100
BOOSTING_RATE = 0.05
ABLATION_FAMILY = "ridge"


@dataclass(frozen=True)
class Candidate:
    family: str
    objective: str
    features: str
    parameter: int | None = None

    def __post_init__(self):
        if self.features not in FEATURES:
            raise ValueError(f"Unknown feature set: {self.features}")


BASELINE = Candidate("baseline", "median", "length")
GRID = [BASELINE] + [
    Candidate(family, objective, features, parameter)
    for family, params in DESIGN.items()
    for objective, features, parameter in product(("direct", "residual"), FEATURES, params)
]


def configuration():
    return {
        "seed": SEED, "inner_folds": INNER_FOLDS,
        "forest_trees": FOREST_TREES, "boosting_stages": BOOSTING_STAGES,
        "boosting_rate": BOOSTING_RATE, "ablation_family": ABLATION_FAMILY,
        "permutation_repeats": PERMUTATION_REPEATS, "bootstrap_draws": BOOTSTRAP_DRAWS,
        "tie_break": ["baseline", "fewer_features", "ridge", "random_forest", "gradient_boosting",
                      "grid_order"],
        "candidates": [asdict(candidate) for candidate in GRID],
    }


def fit(training, candidate, *, columns=None):
    expected = FEATURES[candidate.features]
    columns = allowed_columns(expected if columns is None else columns)
    if columns != expected:
        raise ValueError("Model columns differ from the declared feature set")
    medians = median_map(training)
    if candidate.family == "baseline":
        return dict(candidate=asdict(candidate), columns=columns, medians=medians, pipeline=None)
    cats = [column for column in columns if column in CATEGORICAL]
    nums = [column for column in columns if column not in CATEGORICAL]
    transform = ColumnTransformer([
        ("categorical", OneHotEncoder(handle_unknown="ignore", sparse_output=False), cats),
        ("numeric", StandardScaler() if candidate.family == "ridge" else "passthrough", nums),
    ])
    if candidate.family == "ridge":
        regressor = Ridge(alpha=candidate.parameter)
    elif candidate.family == "random_forest":
        regressor = RandomForestRegressor(
            n_estimators=FOREST_TREES, min_samples_leaf=candidate.parameter, random_state=SEED,
        )
    else:
        regressor = GradientBoostingRegressor(
            n_estimators=BOOSTING_STAGES, max_depth=candidate.parameter,
            learning_rate=BOOSTING_RATE, random_state=SEED,
        )
    pipeline = make_pipeline(transform, regressor)
    target = training.tumor.to_numpy()
    if candidate.objective == "residual":
        baseline, _ = baseline_prediction(training.ref_length, medians)
        target = target - baseline
    pipeline.fit(training[list(columns)], target)
    return dict(candidate=asdict(candidate), columns=columns, medians=medians, pipeline=pipeline)


def predict(model, frame):
    baseline, extrapolated = baseline_prediction(frame.ref_length, model["medians"])
    if model["pipeline"] is None:
        return baseline, extrapolated
    values = model["pipeline"].predict(frame[list(model["columns"])])
    if model["candidate"]["objective"] == "residual":
        values += baseline
    return np.clip(values, 0, 1), extrapolated


def inner_splits(training):
    cv = GroupKFold(n_splits=INNER_FOLDS)
    return list(cv.split(training, groups=training.amplicon))


def inner_scores(training, splits, candidates=GRID):
    errors = {candidate: 0.0 for candidate in candidates}
    for train_idx, valid_idx in splits:
        train, valid = training.iloc[train_idx], training.iloc[valid_idx]
        for candidate in candidates:
            values, _ = predict(fit(train, candidate), valid)
            errors[candidate] += np.abs(valid.tumor.to_numpy() - values).sum()
    return {candidate: error / len(training) for candidate, error in errors.items()}


def best(scores, candidates):
    order = {"baseline": 0, **{family: i for i, family in enumerate(DESIGN, 1)}}
    return min(candidates, key=lambda c: (
        scores[c], c != BASELINE, len(FEATURES[c.features]), order[c.family],
    ))


def select(scores):
    sequence = [c for c in scores if c.features != "geometry"]
    choices = {
        "baseline": BASELINE, "selected": best(scores, scores),
        "sequence_only": best(scores, sequence),
        "sequence_learned": best(scores, [c for c in sequence if c != BASELINE]),
    }
    for family, objective in product(DESIGN, ("direct", "residual")):
        choices[f"{family}_{objective}"] = best(
            scores, [c for c in scores if c.family == family and c.objective == objective],
        )
    for features in FEATURES:
        choices[f"ablation_{features}"] = best(
            scores, [c for c in scores if c.family == ABLATION_FAMILY and c.features == features],
        )
    return choices


def split_provenance(training, splits):
    return {
        "outer_training_amplicons": sorted(training.amplicon.unique()),
        "inner_validation_amplicons": [sorted(training.iloc[indices].amplicon.unique())
                                       for _, indices in splits],
    }


def fit_outer_fold(training, test, candidates=GRID):
    """Pass only design features from the held-out partition to this function."""
    splits = inner_splits(training)
    scores = inner_scores(training, splits, candidates)
    choices = select(scores)
    fitted = {c: fit(training, c) for c in dict.fromkeys(choices.values())}
    results = {name: predict(fitted[candidate], test) for name, candidate in choices.items()}
    provenance = {
        **split_provenance(training, splits),
        "inner_scores": [dict(**asdict(c), mae_pp=100 * score) for c, score in scores.items()],
        "strategies": {name: asdict(c) for name, c in choices.items()},
    }
    return results, fitted[choices["ablation_geometry"]], provenance


def prediction_rows(test, predictions, provenance):
    rows = []
    columns = KEY + ["fold", "gene", "base", "ref_length", "tumor"]
    for name, (values, fallback) in predictions.items():
        candidate = provenance["strategies"][name]
        rows.append(test[columns].assign(
            strategy=name, prediction=values, extrapolated=fallback,
            family=candidate["family"], objective=candidate["objective"],
            features=candidate["features"], parameter=candidate["parameter"],
        ))
    return pd.concat(rows, ignore_index=True)
