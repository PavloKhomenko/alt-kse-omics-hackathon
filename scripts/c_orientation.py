"""Summarize strand-resolved GIAB one-base deletions without pooling donors."""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results/c_orientation"
SITE = ["chrom", "start", "end", "base"]
GROUP = ["donor", *SITE]
LEVELS = (0, 5, 10, 15, 20)


def calculate(rows):
    d = rows.copy()
    if d.duplicated([*GROUP, "run"]).any() or not d.base.isin(["C", "G"]).all():
        raise ValueError("Repeated run or unexpected reference")
    ok = d.qc.eq("eligible") & d.genotype.eq("reference")
    ok &= (d.dp_f >= 25) & (d.dp_r >= 25) & (d.dp_f + d.dp_r >= 100)
    for strand in ("f", "r"):
        dp, alt, one = (d[f"{name}_{strand}"] for name in ("dp", "alt", "del"))
        if not ((0 <= one) & (one <= alt) & (alt <= dp)).all():
            raise ValueError("Inconsistent deletion counts")
        d[f"rate_{strand}"] = one / dp.where(ok)
    d["raw_pp"] = 100 * (d.rate_r - d.rate_f)
    d["c_pp"] = d.raw_pp.where(d.base.eq("G"), -d.raw_pp)
    d["c_higher"] = d.c_pp.gt(0)
    d["g_higher"] = d.c_pp.lt(0)
    d["strong_c"] = d.c_pp.ge(10)
    d["strong_g"] = d.c_pp.le(-10)
    loci = d.groupby(GROUP, as_index=False).agg(
        valid=("c_pp", "count"), raw_pp=("raw_pp", "median"), c_pp=("c_pp", "median"),
        c_runs=("c_higher", "sum"), g_runs=("g_higher", "sum"),
        strong_c_runs=("strong_c", "sum"), strong_g_runs=("strong_g", "sum"))
    loci.loc[loci.valid != 4, ["raw_pp", "c_pp"]] = np.nan
    return d, loci


def summarize(data, keys, thresholds=LEVELS):
    rows = []
    for key, frame in data.groupby(keys):
        for base in ("C", "G", "both"):
            sub = frame if base == "both" else frame[frame.base == base]
            good = sub.dropna(subset=["c_pp"])
            for limit in thresholds:
                sel = good.loc[good.c_pp.abs() >= limit]
                positive = int(sel.c_pp.gt(0).sum())
                rows.append(dict(**dict(zip(keys, key, strict=True)), reference=base, cutoff=limit,
                                 eligible=len(good), excluded=len(sub)-len(good), selected=len(sel),
                                 c=positive, g=int(sel.c_pp.lt(0).sum()), ties=int(sel.c_pp.eq(0).sum()),
                                 reverse=int(sel.raw_pp.gt(0).sum()), forward=int(sel.raw_pp.lt(0).sum()),
                                 fraction_c=positive/len(sel) if len(sel) else np.nan))
    return pd.DataFrame(rows)


def decision(summary):
    test = summary[(summary.cutoff == 10) & (summary.reference != "both")]
    if len(test) != 4 or (test.selected == 0).any():
        return "inconclusive"
    return "consistent" if (test.c > test.g).all() else "mixed"


def match(loci):
    wide = loci.pivot(index=SITE, columns="donor", values="c_pp").reset_index()
    a, b = wide.HG002, wide.HG003
    wide["selected"] = a.abs() >= 10
    wide["sign_relation"] = np.select(
        [a.isna() | b.isna(), (a == 0) | (b == 0), a * b > 0],
        ["missing", "tie", "same"], default="opposite")
    wide["outcome"] = np.select(
        [a.isna(), ~wide.selected, b.isna(), b.abs() < 10, a*b > 0],
        ["incomplete_HG002", "below_HG002", "incomplete_HG003", "below_HG003", "same_strong"],
        default="opposite_strong")
    return wide


def main():
    runs, loci = calculate(pd.read_csv(OUT / "counts.tsv", sep="\t"))
    summary = summarize(loci, ["donor"])
    paired = match(loci)
    tables = dict(runs=runs, loci=loci, summary=summary, matched=paired,
                  by_run=summarize(runs, ["donor", "run"]),
                  chromosomes=summarize(loci, ["donor", "chrom"], [10]),
                  exclusions=runs.groupby(["donor", "run", "base", "qc"]).size().reset_index(name="loci"))
    for name, frame in tables.items():
        frame.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.12g")
    print(decision(summary))
    print(summary[summary.cutoff.eq(10)].to_string(index=False))
    print(paired.outcome.value_counts())


if __name__ == "__main__":
    main()
