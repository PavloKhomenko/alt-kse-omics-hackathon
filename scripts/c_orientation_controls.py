"""Predefined GIAB control comparisons. Each locus contributes once per donor."""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results/c_controls"
SITE = ["donor", "chrom", "start", "end", "base", "window"]
SEED = 20261220


def run_effects(d):
    d = d.copy()
    if not d.base.isin(list("ACGT")).all() or d.duplicated([*SITE, "run"]).any():
        raise ValueError("Invalid locus or repeated run")
    d["pair"] = np.where(d.base.isin(["G", "C"]), "CG", "AT")
    direction = np.where(d.base.isin(["C", "T"]), 1, -1)
    minor = d[["dp_f", "dp_r"]].min(axis=1)
    dp = d.dp_f + d.dp_r
    ok = d.genotype.eq("reference") & d.qc.eq("eligible") & (minor >= 25) & (dp >= 100)
    for strand in ("f", "r"):
        vals = d[[f"del_{strand}", f"ins_{strand}", f"alt_{strand}", f"dp_{strand}"]]
        if (vals.isna().any().any() or (vals < 0).any().any()
                or (vals.iloc[:, :2].sum(axis=1) > vals.iloc[:, 2]).any()
                or (vals.iloc[:, 2] > vals.iloc[:, 3]).any()):
            raise ValueError("Inconsistent allele counts")
    d["offset"] = direction * (d.offset_f - d.offset_r).where(ok)
    if d.loc[ok, "offset"].isna().any():
        raise ValueError("Missing eligible read positions")
    for event in ["del", "ins"]:
        diff = d[event + "_f"] / d.dp_f.where(ok) - d[event + "_r"] / d.dp_r.where(ok)
        d[event + "_pp"] = 100 * direction * diff
    d["deep"] = minor >= 50
    d["balanced"] = 3 * minor >= dp
    return d


def aggregate(d):
    loci = d.groupby(SITE + ["pair"], as_index=False).agg(
        n=("del_pp", "count"), del_pp=("del_pp", "median"), ins_pp=("ins_pp", "median"),
        offset=("offset", "median"), deep=("deep", "all"), balanced=("balanced", "all"))
    return loci[loci.n == 4].copy()


def stats(x):
    if x.isna().any():
        raise ValueError("Incomplete observations")
    selected = x.abs() >= 10
    n = int(selected.sum())
    positive = int((x >= 10).sum())
    return dict(eligible=len(x), selected=n, positive=positive, negative=n-positive,
                fraction=positive/n if n else np.nan, all_positive=int((x > 0).sum()),
                ties=int((x == 0).sum()), median_pp=x.median() if len(x) else np.nan)


def bootstrap(x, windows, draws=2000):
    # Include empty windows in the original sampling frame.
    counts = pd.DataFrame({"window": x.window, "pos": x.del_pp >= 10, "n": x.del_pp.abs() >= 10})
    totals = counts.groupby("window").sum().reindex(windows, fill_value=0).to_numpy()
    indices = np.random.default_rng(SEED).integers(len(windows), size=(draws, len(windows)))
    pos, n = totals[indices].sum(axis=1).T
    rates = pos[n > 0] / n[n > 0]
    lo, hi = np.quantile(rates, [.025, .975]) if len(rates) else (np.nan, np.nan)
    return dict(draws=draws, valid=len(rates), lower=lo, upper=hi)


def decision(fractions):
    if not len(fractions) or pd.isna(fractions).any():
        return "inconclusive"
    return "advance" if min(fractions) > .5 else "mixed"


def analyze(data):
    runs = run_effects(data)
    loci = aggregate(runs)
    controls, checks, omissions, decisions = [], [], [], []
    windows = sorted(runs.window.unique())
    for donor, group in loci.groupby("donor"):
        for pair, subset in group.groupby("pair"):
            for event in ("del", "ins"):
                for base in ["both", *pair]:
                    x = subset if base == "both" else subset[subset.base == base]
                    controls.append(dict(donor=donor, pair=pair, base=base, event=event,
                                         **stats(x[event + "_pp"])))
        cg = group[group.pair == "CG"]
        required = []
        for label, x in [("all", cg), ("deep", cg[cg.deep]), ("balanced", cg[cg.balanced]),
                         ("earlier", cg[cg.offset <= -10]), ("near", cg[cg.offset.abs() < 10]),
                         ("later", cg[cg.offset >= 10])]:
            rec = stats(x.del_pp)
            checks.append(dict(donor=donor, check=label, **rec))
            if label in ("deep", "balanced"):
                required.append(rec["fraction"])
        complete = runs.merge(cg[SITE], on=SITE, validate="many_to_one")
        if complete.run.nunique() != 4:
            raise ValueError("Expected four technical runs")
        for run in sorted(complete.run.unique()):
            remaining = complete.loc[complete.run != run].groupby(SITE).del_pp.median()
            rec = stats(remaining)
            omissions.append(dict(donor=donor, kind="run", omitted=run, **rec))
            required.append(rec["fraction"])
        for window in windows:
            rec = stats(cg.loc[cg.window != window, "del_pp"])
            omissions.append(dict(donor=donor, kind="window", omitted=window, **rec))
            required.append(rec["fraction"])
        decisions.append(dict(donor=donor, verdict=decision(required), **bootstrap(cg, windows)))
    return dict(loci=loci, controls=pd.DataFrame(controls), checks=pd.DataFrame(checks),
                omissions=pd.DataFrame(omissions), decision=pd.DataFrame(decisions))


if __name__ == "__main__":
    tables = analyze(pd.read_csv(OUT / "counts.tsv", sep="\t"))
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.12g")
    print(tables["decision"].to_string(index=False))
