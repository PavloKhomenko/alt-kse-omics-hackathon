"""Prespecified recurrence scores with chromosome-local evaluation."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline, make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from homopolymer_features import CATEGORICAL, SEQUENCE


MOTIF = ("forward", "reverse")
COMBINED = SEQUENCE + MOTIF
STRATEGIES = ("constant", "base_rate", "motif", "sequence", "combined")
CONSTANT = 0.5
REGULARIZATION_C = 1.0


def _logistic_options():
    options = {"solver": "lbfgs", "max_iter": 1000, "class_weight": None}
    # Newer scikit-learn releases express the same penalty as alpha = 1 / C.
    if "alpha" in LogisticRegression().get_params():
        options.update(alpha=1 / REGULARIZATION_C, l1_ratio=0.0)
    else:
        options.update(C=REGULARIZATION_C, penalty="l2")
    return options


def configuration():
    return {
        "group": "chrom",
        "strategies": STRATEGIES,
        "constant": CONSTANT,
        "base_rate": {"column": "base", "fallback": "training prevalence"},
        "motif": {"columns": MOTIF, "reduction": "max"},
        "sequence": SEQUENCE,
        "combined": COMBINED,
        "preprocessing": {
            "categorical": CATEGORICAL,
            "encoder": "OneHotEncoder(handle_unknown=ignore)",
            "numeric": "StandardScaler",
        },
        "logistic": {"penalty": "l2", "C": REGULARIZATION_C, "options": _logistic_options()},
    }


@dataclass(frozen=True)
class FittedModels:
    prevalence: float
    base_rates: dict[str, float]
    sequence: Pipeline
    combined: Pipeline


def _fit_logistic(data, target, columns):
    numeric = [column for column in columns if column not in CATEGORICAL]
    preprocessing = ColumnTransformer([
        ("categorical", OneHotEncoder(handle_unknown="ignore", sparse_output=False), list(CATEGORICAL)),
        ("numeric", StandardScaler(), numeric),
    ])
    pipeline = make_pipeline(preprocessing, LogisticRegression(**_logistic_options()))
    return pipeline.fit(data.loc[:, list(columns)], target)


def _check_alignment(data, y):
    if not data.index.equals(y.index):
        raise ValueError("Recurrence labels must align with the design rows")


def fit_models(data, y):
    """Fit from design features at loci with observed recurrence labels."""
    _check_alignment(data, y)
    observed = y.notna()
    training = data.loc[observed, list(COMBINED)]
    target = y.loc[observed]
    if set(target.unique()) != {0, 1}:
        raise ValueError("Recurrence fitting requires both binary outcome classes")
    return FittedModels(
        prevalence=float(target.mean()),
        base_rates=target.groupby(training.base, observed=True).mean().to_dict(),
        sequence=_fit_logistic(training, target, SEQUENCE),
        combined=_fit_logistic(training, target, COMBINED),
    )


def predict_models(fitted, data):
    """Score design rows in input order using fitted preprocessing and models."""
    return pd.DataFrame({
        "constant": CONSTANT,
        "base_rate": data.base.map(fitted.base_rates).astype(float).fillna(fitted.prevalence),
        "motif": data.loc[:, list(MOTIF)].max(axis=1, skipna=False),
        "sequence": fitted.sequence.predict_proba(data.loc[:, list(SEQUENCE)])[:, 1],
        "combined": fitted.combined.predict_proba(data.loc[:, list(COMBINED)])[:, 1],
    }, index=data.index)


def held_out(data, y):
    """Score every locus using only labeled loci on other chromosomes for fitting."""
    _check_alignment(data, y)
    if data.chrom.isna().any() or data.chrom.nunique() < 2:
        raise ValueError("Held-out prediction requires at least two chromosomes and no missing chromosome")
    scores = pd.DataFrame(index=data.index, columns=list(STRATEGIES), dtype=float)
    for chrom in data.chrom.unique():
        test = data.chrom.eq(chrom).to_numpy(dtype=bool)
        fitted = fit_models(data.iloc[~test], y.iloc[~test])
        scores.iloc[test] = predict_models(fitted, data.iloc[test]).to_numpy()
    return scores
