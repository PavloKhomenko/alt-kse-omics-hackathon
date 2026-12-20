"""Compare deletion asymmetry on each aligner's own and jointly passing reads.

Counts are pooled for auditing only. Each sample contributes once to each
median. Strand always means the original primary alignment direction.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LOCUS = ["chrom", "start", "end", "group"]
ARMS = ["original", "mini", "bwa"]
PAIRS = [("original", "bwa"), ("mini", "bwa"), ("original", "mini")]
MIN_DEPTH = 25


def paired(counts, common):
    """Require both strands in both arms and compute the shift before pooling."""
    prefix = "common" if common else "own"
    rates = {}
    for arm in ("left", "right"):
        depth = counts["common" if common else arm + "_pass"]
        events = counts[("common_" if common else "") + arm + "_del1"]
        rates[arm] = events / depth.where(depth >= MIN_DEPTH)
    rates = pd.DataFrame(rates)
    # An absent strand is missing evidence, including when absent from the entire file.
    forward = rates.loc[rates.index.get_level_values("strand") == "+"].droplevel("strand")
    reverse = rates.loc[rates.index.get_level_values("strand") == "-"].droplevel("strand")
    delta = (100 * (reverse - forward)).dropna()
    delta["shift"] = delta.right - delta.left
    delta["flip"] = delta.left * delta.right < 0
    delta["large"] = delta["shift"].abs() >= 5
    by_site = delta.groupby(level=LOCUS)
    summary = by_site[["left", "right", "shift"]].median().add_prefix(prefix + "_").add_suffix("_pp")
    summary.insert(0, prefix + "_samples", by_site.size())
    summary[prefix + "_sample_flips"] = by_site.flip.sum()
    summary[prefix + "_sample_large"] = by_site.large.sum()
    flagged = delta.loc[delta.flip | delta.large].rename(
        columns={"left": "left_pp", "right": "right_pp", "shift": "shift_pp"})
    return summary, flagged.assign(subset=prefix).reset_index()


def compare(data, sites, left, right, flags):
    a, b = data[left], data[right]
    passed_a, passed_b = a.str.fullmatch("[0-9]+"), b.str.fullmatch("[0-9]+")
    shared = passed_a & passed_b
    del_a, del_b = a.eq("3"), b.eq("3")
    masks = {
        "left_pass": passed_a, "right_pass": passed_b, "common": shared,
        "lost": passed_a & ~passed_b, "gained": passed_b & ~passed_a,
        "neither": ~passed_a & ~passed_b,
        "left_del1": del_a, "right_del1": del_b,
        "common_left_del1": shared & del_a, "common_right_del1": shared & del_b,
        "changed_length": shared & a.ne(b), "changed_del1": shared & (del_a ^ del_b),
        "lost_del1": del_a & ~passed_b, "gained_del1": del_b & ~passed_a,
    }
    keys = [*LOCUS, "sample", "strand"]
    weighted = data[keys].assign(total=data.n, **{k: data.n.where(v, 0) for k, v in masks.items()})
    counts = weighted.groupby(keys).sum()
    sites = sites.assign(left=left, right=right)
    grid = sites.merge(pd.DataFrame({"strand": ["+", "-"]}), how="cross")
    totals = counts.groupby(level=[*LOCUS, "strand"]).sum()
    audit = grid.join(totals, on=[*LOCUS, "strand"])
    audit[totals.columns] = audit[totals.columns].fillna(0).astype("int64")
    for common in (False, True):
        table, flagged = paired(counts, common)
        flags.append(flagged.assign(left=left, right=right))
        sites = sites.join(table, on=LOCUS)
    for col in ("own_samples", "common_samples", "own_sample_flips", "common_sample_flips",
                "own_sample_large", "common_sample_large"):
        sites[col] = sites[col].fillna(0).astype(int)
    for subset in ("own", "common"):
        lval = sites[subset + "_left_pp"]
        rval = sites[subset + "_right_pp"]
        change = sites[subset + "_shift_pp"]
        sites[subset + "_flip"] = (lval * rval < 0).astype("boolean").where(lval.notna())
        sites[subset + "_review"] = sites[subset + "_flip"] | (change.abs() >= 5)
    return sites, audit


def summarize(data, sites, flags=None):
    if (data.empty or data[[*LOCUS, "sample", *ARMS]].isna().any().any()
            or not data.strand.isin(["+", "-"]).all()
            or not pd.api.types.is_integer_dtype(data.n) or (data.n <= 0).any()):
        raise ValueError("Invalid read transitions")
    if sites.duplicated(LOCUS).any() or not data.set_index(LOCUS).index.isin(sites.set_index(LOCUS).index).all():
        raise ValueError("Ambiguous or unknown site")
    data = data.copy()
    data[ARMS] = data[ARMS].astype(str)
    if flags is None:
        flags = []
    summaries, audits = zip(*(compare(data, sites, *pair, flags) for pair in PAIRS))
    return pd.concat(summaries, ignore_index=True), pd.concat(audits, ignore_index=True)


def main():
    meta = pd.read_csv(ROOT / "results/mechanisms/sites.tsv", sep="\t")
    cols = [*LOCUS, "gene", "amplicon", "positive", "category"]
    sites = meta.loc[meta.base == "G", cols].drop_duplicates()
    if len(sites) != 118 or sites.positive.sum() != 12:
        raise ValueError("Expected 59 archived G4 sites in both cohorts")
    data = pd.read_csv(ROOT / "results/realign/transitions.tsv.gz", sep="\t",
                       dtype={k: str for k in ARMS}, keep_default_na=False)
    flags = []
    summaries, audits = summarize(data, sites, flags)
    flagged = pd.concat(flags, ignore_index=True).merge(sites, on=LOCUS, validate="many_to_one")
    out = ROOT / "results/realign"
    out.mkdir(exist_ok=True)
    # Marginal exclusion reasons for every arm. The archive retains joint transitions.
    reasons = data.melt(id_vars=[*LOCUS, "strand", "n"], value_vars=ARMS,
                        var_name="arm", value_name="reason")
    reasons.loc[reasons.reason.str.isdecimal(), "reason"] = "counted"
    reasons = reasons.groupby([*LOCUS, "strand", "arm", "reason"], as_index=False).n.sum()
    for name, frame in [("sites", summaries), ("counts", audits), ("filters", reasons),
                        ("flagged_samples", flagged)]:
        frame.to_csv(out / f"{name}.tsv", sep="\t", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
