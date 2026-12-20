"""Compare ALT homopolymer instability and directional one-base deletions."""
import pandas as pd
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = RES / "strand_by_length"
SITE = ["chrom", "start", "end"]
KEY = ["group", *SITE, "sample"]


def measure():
    qc = pd.read_csv(RES / "hp_site_qc.tsv", sep="\t")
    qc = qc.loc[qc.status == "usable", SITE + ["gene", "amplicon", "base", "ref_length"]]
    d = pd.read_csv(RES / "hp_length_counts.tsv", sep="\t")
    d["del1"] = d.n.where(d.length == d.ref_length - 1, 0)
    d["other"] = d.n.where(d.length != d.ref_length, 0)
    c = d.groupby(KEY + ["strand"])[["n", "del1", "other"]].sum()
    f = pd.read_csv(RES / "hp_read_filter.tsv", sep="\t").set_index(KEY + ["strand"])
    pd.testing.assert_series_equal(c.n, f.loc[f.n_counted > 0, "n_counted"].sort_index(), check_names=False)
    combined = c.groupby(level=KEY).sum()
    combined = combined[combined.n >= 100]
    noise = (100 * combined.other / combined.n).groupby(level=KEY[:-1]).agg(noise_pct="median", covered="size")
    paired = c[c.n >= 25].unstack("strand").dropna()

    def diff(col):
        rates = paired[col] / paired.n
        return 100 * (rates["-"] - rates["+"])
    delta = pd.DataFrame({"gap": diff("del1"), "all_gap": diff("other")})
    stats = delta.groupby(level=KEY[:-1]).agg(delta_pp=("gap","median"), paired=("gap","size"),
                                              all_delta_pp=("all_gap","median"))
    grid = qc.merge(pd.DataFrame({"group": ["tumor", "blood"]}), how="cross")
    t = grid.join(noise, on=KEY[:-1]).join(stats, on=KEY[:-1])
    for col in ["covered", "paired"]:
        t[col] = t[col].fillna(0).astype(int)
    t["gap_pp"] = t.delta_pp.abs()
    t["all_gap_pp"] = t.all_delta_pp.abs()
    return t


def summarize(t):
    rows = []
    for (group, length), subset in t.groupby(["group", "ref_length"]):
        for base in ["all", *sorted(subset.base.unique())]:
            x = subset if base == "all" else subset[subset.base == base]
            n = x.loc[x.covered >= 10, "noise_pct"]
            y = x[x.paired >= 10]
            gap = y.gap_pp
            rows.append(dict(group=group, length=length, base=base, usable=len(x),
                             n_noise=len(n), median_noise_pct=n.median(), n_gap=len(y),
                             median_gap_pp=gap.median(), max_gap_pp=gap.max(),
                             all_changes_ge10=(y.all_gap_pp >= 10).sum(),
                             **{f"del1_ge{v}": (gap >= v).sum() for v in [5, 10, 15, 20]}))
    return pd.DataFrame(rows)


def cross_cohort(t):
    shared = t[(t.paired >= 10) & (t.ref_length == 4)].pivot(
        index=[*SITE, "gene", "base", "amplicon"], columns="group", values="delta_pp")
    hits = shared[shared.tumor.abs() >= 10].copy()
    hits["replicated"] = (hits.blood.abs() >= 10) & (hits.tumor * hits.blood > 0)
    return hits.reset_index().sort_values("tumor", key=lambda x: x.abs(), ascending=False)


def orientation(t):
    """Positive values indicate more deletions in the expected CCCC read orientation."""
    x = t[(t.ref_length == 4) & t.base.isin(["G", "C"]) & (t.paired >= 10)].copy()
    x["c_minus_g_pp"] = x.delta_pp.where(x.base == "G", -x.delta_pp)
    rows = []
    for group, subset in x.groupby("group"):
        for base in ["C", "G", "both"]:
            d = subset if base == "both" else subset[subset.base == base]
            for threshold in [0, 5, 10, 15, 20]:
                gap = d.loc[d.c_minus_g_pp.abs() >= threshold, "c_minus_g_pp"]
                rows.append(dict(group=group, reference=base, threshold_pp=threshold,
                                 eligible=len(d), selected=len(gap), c_higher=(gap > 0).sum(),
                                 g_higher=(gap < 0).sum(), tied=(gap == 0).sum()))
    return pd.DataFrame(rows)


def plot(t, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    ink, muted, grid = "#152E41", "#506779", "#DFE7EB"
    palette = {"A": "#4363AE", "C": "#008375", "G": "#C13E21", "T": "#8555AA"}
    lengths = sorted(t.ref_length.unique())
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.6), height_ratios=[1, 2])
    fig.subplots_adjust(left=.085, right=.978, top=.80, bottom=.145, wspace=.16, hspace=.43)
    fig.text(.04, .945, "Довжина повтору, нестабільність і напрямок делецій",
             fontsize=21, weight="bold", color=ink)
    fig.text(.04, .898, "Серед чотиримерів у пухлинах 8 із 9 локусів з асиметрією ≥10 в.п. — GGGG.",
             fontsize=13, color=muted)
    rng = np.random.default_rng(41)
    for col, (group, title) in enumerate([("tumor", "Пухлини  ·  38 зразків"), ("blood", "Кров  ·  29 зразків")]):
        top, bot = axes[:, col]
        s = summary[(summary.group == group) & (summary.base == "all")]
        for ax in (top, bot):
            ax.set_xlim(3.52, 8.48)
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, colors=muted, pad=6)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color=grid, lw=.8)
        top.set_title(title, loc="left", color=ink, weight="bold", fontsize=15, pad=12)
        top.set_ylim(0, 40)
        top.set_yticks([0, 10, 20, 30, 40])
        top.plot(lengths, s.median_noise_pct, color=ink, marker="o", lw=2)
        for row in s.itertuples():
            top.text(row.length, row.median_noise_pct + 3, f"{row.median_noise_pct:.1f}%".replace(".", ","),
                     ha="center", color=ink, weight="bold")
        top.set_xticks(lengths, [f"{r.length}  (n={r.n_noise})" for r in s.itertuples()])
        bot.set_ylim(-3, 93)
        bot.set_yticks([0, 10, 20, 40, 60, 80])
        bot.axhline(10, color=muted, linestyle="--", lw=1)
        bot.set_xticks(lengths, [f"{r.length}  (n={r.n_gap})" for r in s.itertuples()])
        for i, (base, color) in enumerate(palette.items()):
            x = t[(t.group == group) & (t.paired >= 10) & (t.base == base)]
            xx = x.ref_length + (i - 1.5)*.18 + rng.uniform(-.065, .065, len(x))
            bot.scatter(xx, x.gap_pp, c=color, s=27, linewidths=.35, edgecolors="white", alpha=.8)
        bot.scatter(s.length, s.median_gap_pp, color=ink, marker="_", s=320, linewidths=2.5, zorder=4)
        bot.set_xlabel("Довжина повтору в основах", labelpad=10, color=ink)
        if col == 0:
            top.set_ylabel("Медіанна частка змін\nдовжини, %", color=ink)
            bot.set_ylabel("Асиметрія делецій однієї основи, в.п.", color=ink)
    legend = [Line2D([], [], color=c, marker="o", ls="", label=b) for b, c in palette.items()]
    legend.append(Line2D([], [], color=ink, marker="_", markersize=16, markeredgewidth=2.5,
                         ls="", label="Медіана"))
    fig.legend(handles=legend, frameon=False, ncol=5, loc="center", bbox_to_anchor=(.54,.508),
               columnspacing=1.4, handletextpad=.35, labelcolor=ink)
    fig.text(.04, .046, "Кожна точка — один локус. Асиметрія — модуль медіани парних різниць між напрямками.",
             color=muted, fontsize=10)
    fig.text(.04, .02, "n — кількість локусів із ≥10 зразками за критеріями відповідної панелі. Пунктир — описовий поріг 10 в.п.",
             color=muted, fontsize=10)
    fig.savefig(OUT / "length_and_strand.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    data = measure()
    stats = summarize(data)
    OUT.mkdir(exist_ok=True)
    for name, table in [("sites", data), ("summary", stats), ("four_mer_hits", cross_cohort(data)),
                        ("orientation", orientation(data))]:
        table.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.8g")
    plot(data, stats)
