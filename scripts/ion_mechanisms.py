"""Sample-balanced comparisons on archived ALT four-mers."""
from itertools import islice

import pandas as pd
import pysam

from ion_offsets import BAMS, OUTPUT, RES, ROOT, SITE

OUT = RES / "mechanisms"
LOCUS = ["group", *SITE]
SAMPLE = [*LOCUS, "sample"]
STRAND = [*SAMPLE, "strand"]
DEPTH = 25


def audit_flow(path, cohort, run):
    with pysam.AlignmentFile(str(path), ignore_truncation=True) as bam:
        orders = {g["ID"]: g.get("FO", "") for g in bam.header.to_dict()["RG"]}
        records = list(islice(bam, 100))
    zf = zm = complete = 0
    for r in records:
        order = orders.get(r.get_tag("RG"), "") if r.has_tag("RG") else ""
        zf += r.has_tag("ZF")
        zm += r.has_tag("ZM")
        if order and r.has_tag("ZF") and 0 <= r.get_tag("ZF") < len(order) and r.has_tag("ZM"):
            complete += 1
    return dict(cohort=cohort, run=run, groups=len(orders), with_order=sum(map(bool, orders.values())),
                inspected=len(records), ZF=zf, ZM=zm, order_index_and_ZM=complete)


def flow(samples):
    rows = [audit_flow(BAMS / f"{s}.bam", "ALT", s) for s in sorted(samples)]
    rows.append(audit_flow(ROOT / "work/giab/header.bam", "HG002", "SRR1767406"))
    for cohort, folder, ids in [("HG002", "ml-review/offpanel", [7, 8, 9]),
                                ("HG003", "hg003", [11, 14, 15, 17])]:
        for i in ids:
            run = f"SRR{1767400 + i}"
            rows.append(audit_flow(ROOT / "work" / folder / run / "header.bam", cohort, run))
    if any(r["inspected"] != 100 for r in rows):
        raise ValueError("Incomplete BAM prefix")
    return pd.DataFrame(rows)


def comparisons(data):
    """Compute within-sample directional fractions and paired differences in pp."""
    data = data.copy()
    metrics = {"del1": data.length == 3, "ins1": data.length == 5,
               "deletion": data.length < 4, "insertion": data.length > 4,
               "exact": data.length == 4}
    for name, mask in metrics.items():
        data[name] = data.n.where(mask, 0)
    counts = data.groupby(STRAND)[["n", *metrics]].sum()
    eligible = counts.loc[counts.n >= DEPTH].copy()
    eligible[list(metrics)] = eligible[list(metrics)].div(eligible.n, axis=0)
    positions = data.groupby([*STRAND, "offset"])[["n", "del1"]].sum().reset_index()
    # Positions sorted by groupby, so earlier offset wins ties.
    modes = positions.loc[positions.groupby(STRAND).n.idxmax()].set_index(STRAND)
    eligible["offset"] = modes.offset
    eligible["mode_share"] = modes.n / eligible.n
    strong = positions.loc[positions.n >= DEPTH].copy()
    strong["rate"] = strong.del1 / strong.n
    by_direction = strong.groupby(STRAND)
    first, last = by_direction.first(), by_direction.last()
    eligible["late_pp"] = (100 * (last.rate - first.rate)).where(last.offset - first.offset >= 10)

    wide = eligible.del1.unstack("strand").reindex(columns=["+", "-"]).dropna()
    pairs = pd.DataFrame({"reverse_pp": 100 * (wide["-"] - wide["+"])})
    shared = positions.set_index([*SAMPLE, "offset", "strand"])[["n", "del1"]].unstack("strand")
    shared = shared.reindex(columns=pd.MultiIndex.from_product([["n", "del1"], ["+", "-"]])).dropna()
    weight = shared.n.min(axis=1)
    rates = shared.del1 / shared.n
    matched = pd.DataFrame({"weight": weight, "delta": weight * (rates["-"] - rates["+"])})
    sums = matched.groupby(level=SAMPLE).sum()
    pairs["equal_offset_n"] = sums.weight.reindex(pairs.index, fill_value=0)
    pairs["matched_pp"] = (100 * sums.delta / sums.weight).where(sums.weight >= DEPTH).reindex(pairs.index)
    return eligible, pairs


def summarize(data, sites):
    eligible, pairs = comparisons(data)
    direction = eligible.groupby([*LOCUS, "strand"]).median().rename(columns={"n": "median_depth"})
    direction["samples"] = eligible.groupby([*LOCUS, "strand"]).size()
    direction["late_samples"] = eligible.groupby([*LOCUS, "strand"]).late_pp.count()
    paired = pairs.groupby(LOCUS).agg(paired=("reverse_pp", "size"), reverse_pp=("reverse_pp", "median"),
                                      matched=("matched_pp", "count"), matched_pp=("matched_pp", "median"),
                                      equal_offset_n=("equal_offset_n", "median"))
    grid = sites.merge(pd.DataFrame({"group": ["blood", "tumor"]}), how="cross")
    grid = grid.merge(pd.DataFrame({"strand": ["+", "-"]}), how="cross")
    table = grid.join(direction, on=[*LOCUS, "strand"]).join(paired, on=LOCUS)
    for col in ["samples", "late_samples", "paired", "matched"]:
        table[col] = table[col].fillna(0).astype(int)
    table["abs_reverse_pp"] = table.reverse_pp.abs()
    for name in ["matched", "late_samples", "paired"]:
        table[name + "_10"] = table[name] >= 10
    grouped = table.groupby(["group", "category", "strand"])
    measures = ["del1", "ins1", "deletion", "insertion", "exact", "offset", "mode_share",
                "abs_reverse_pp", "samples", "paired", "matched", "late_samples"]
    summary = grouped[measures].median().join(grouped[["paired_10", "matched_10", "late_samples_10"]].sum())
    summary["sites"] = grouped.size()
    summary["supported_sites"] = grouped.del1.count()
    summary["paired_sites"] = grouped.reverse_pp.count()
    return table, summary.reset_index()


def main():
    data = pd.read_csv(OUTPUT, sep="\t")
    scores = pd.read_csv(RES / "motifs/scores.tsv", sep="\t")
    sites = scores.loc[scores.table == "HiQ", [*SITE, "gene", "amplicon", "base", "positive"]].copy()
    sites["category"] = "other"
    sites.loc[sites.base == "G", "category"] = "G4_control"
    sites.loc[sites.positive, "category"] = "case"
    if sites.category.value_counts().to_dict() != {"case": 6, "G4_control": 53, "other": 236}:
        raise ValueError("Unexpected short10 cohort")
    table, summary = summarize(data, sites)
    OUT.mkdir(exist_ok=True)
    for name, result in [("flow", flow(data["sample"].unique())), ("sites", table),
                         ("cases", table[table.positive]), ("groups", summary)]:
        result.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
