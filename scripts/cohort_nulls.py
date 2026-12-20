"""Synthetic null stress test for the first outlier screen, before QC vetoes.

Each simulated site is an independent cohort with no biological variant.
The beta-binomial scenarios allow sample-specific background fractions
with intraclass correlation rho. These are illustrative stress settings,
not fitted ALT error rates or an estimate of clinical specificity.
"""
from itertools import product

import numpy as np
import pandas as pd

from two_cohort_rules import ALT_MIN, EXCESS_MIN, RES, Z_MIN, robust_z

SEED = 20261220
COHORTS = {"tumor": 38, "blood": 29}


def screen(counts, depth, group):
    """Rows are independent null cohorts, columns are samples within each."""
    reps, size = counts.shape
    start = np.repeat(np.arange(reps) * 10, size)
    grid = pd.DataFrame(dict(group=group, chrom="synthetic", start=start, end=start + 4,
                             length=3, sample=np.tile(np.arange(size), reps),
                             dp=depth, alt=counts.ravel(), af=counts.ravel() / depth))
    g = robust_z(grid)
    hit = (g.z >= Z_MIN) & (g.excess >= EXCESS_MIN) & (g.alt >= ALT_MIN)
    return int(hit.sum()), g.loc[hit, "start"].nunique()


def simulate(reps=500, seed=SEED):
    rng = np.random.default_rng(seed)
    rows = []
    for group, depth, mean, rho in product(COHORTS, (100, 500), (.01, .05), (0., .01)):
        size = COHORTS[group]
        shape = (reps, size)
        if rho:
            concentration = 1 / rho - 1
            p = rng.beta(mean * concentration, (1 - mean) * concentration, size=shape)
        else:
            p = mean
        counts = rng.binomial(depth, p, size=shape)
        hits, affected = screen(counts, depth, group)
        rows.append(dict(seed=seed, group=group, samples=size, depth=depth, background=mean,
                         model="beta_binomial" if rho else "binomial", rho=rho,
                         cohorts=reps, tests=counts.size, false_flags=hits,
                         flag_rate=hits / counts.size, cohorts_flagged=affected,
                         cohort_flag_rate=affected / reps))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    simulate().to_csv(RES / "cohort_nulls.tsv", sep="\t", index=False, float_format="%.9g")
