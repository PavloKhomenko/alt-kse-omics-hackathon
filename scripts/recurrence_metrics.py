"""Evaluate fixed out-of-chromosome recurrence scores."""

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from homopolymer_metrics import top_weights


STRATEGIES = ("constant", "base_rate", "motif", "sequence", "combined")
BASES = ("A", "C", "G", "T")
BOOTSTRAP_DRAWS = 2000
SEED = 2026
BUDGET = 20


def _stratum_scores(part):
    n = len(part)
    labels = part["positive"].to_numpy(dtype=float)
    positives = int(labels.sum())
    ap = {
        name: float(average_precision_score(labels, part[name])) if positives else np.nan
        for name in STRATEGIES
    }
    return dict(n=n, positives=positives, prevalence=positives / n if n else np.nan), ap


def evaluate(df):
    """Return the paired chromosome summary, regional APs, and pooled/base metrics."""
    measurements = df[["positive", *STRATEGIES]].to_numpy(dtype=float)
    if not np.isfinite(measurements).all() or not np.isin(measurements[:, 0], [0, 1]).all():
        raise ValueError("Evaluation requires binary outcomes and finite scores at every locus")
    if df["chrom"].isna().any() or not df["base"].isin(BASES).all():
        raise ValueError("Evaluation requires a chromosome and canonical base at every locus")

    rows = []
    for chrom, part in df.groupby("chrom", sort=True, observed=True):
        counts, ap = _stratum_scores(part)
        rows.append(dict(chrom=chrom, **counts, **ap))
    regional = pd.DataFrame(rows, columns=["chrom", "n", "positives", "prevalence", *STRATEGIES])
    regional["delta"] = regional["combined"] - regional["base_rate"]
    regional["combined_vs_sequence"] = regional["combined"] - regional["sequence"]

    paired = regional["delta"].dropna().to_numpy(dtype=float)
    ci_low = ci_high = np.nan
    if paired.size:
        rng = np.random.default_rng(SEED)
        draws = rng.choice(paired, size=(BOOTSTRAP_DRAWS, paired.size), replace=True)
        ci_low, ci_high = np.quantile(draws.mean(axis=1), [0.025, 0.975])

    rows = []
    subsets = [("pooled", "all", df)]
    subsets.extend(("base", base, df.loc[df["base"].eq(base)]) for base in BASES)
    for stratum, level, part in subsets:
        counts, ap = _stratum_scores(part)
        for strategy in STRATEGIES:
            hits20 = np.nan
            if stratum == "pooled" and len(part) >= BUDGET:
                weights = top_weights(part[strategy].to_numpy(dtype=float), BUDGET)
                hits20 = float(weights @ part["positive"].to_numpy(dtype=float))
            rows.append(dict(strategy=strategy, stratum=stratum, level=level, **counts,
                             ap=ap[strategy], hits20=hits20))

    summary = dict(
        n=len(df),
        positives=int(measurements[:, 0].sum()),
        prevalence=float(measurements[:, 0].mean()) if len(df) else np.nan,
        regions=len(regional),
        paired_regions=int(paired.size),
        omitted_regions=regional.loc[regional["delta"].isna(), "chrom"].tolist(),
        delta=float(paired.mean()) if paired.size else np.nan,
        wins=int((paired > 0).sum()),
        ci_low=float(ci_low),
        ci_high=float(ci_high),
        combined_vs_sequence=float(regional["combined_vs_sequence"].mean()) if paired.size else np.nan,
    )
    return summary, regional, pd.DataFrame(rows)
