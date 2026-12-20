"""Plot paired donor-level differences from the saved orientation audit."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from c_orientation import OUT


def main():
    matched = pd.read_csv(OUT / "matched.tsv", sep="\t").dropna(subset=["HG002", "HG003"])
    colors = {"C": "#007F76", "G": "#BC4821"}
    ink = "#163248"
    fig, ax = plt.subplots(figsize=(8, 7.6))
    fig.subplots_adjust(left=.14, right=.96, bottom=.18, top=.84)
    fig.text(.055, .935, "У якому напрямку частіше зникає одна основа?",
             fontsize=15, color=ink, weight="bold")
    fig.text(.055, .889, f"{len(matched)} спільні локуси  ·  Кожна точка — медіани чотирьох прогонів на донора",
             fontsize=10, color=ink)
    ax.set(xlim=(-80, 80), ylim=(-80, 80), xlabel="HG002  ·  CCCC мінус GGGG, в.п.",
           ylabel="HG003  ·  CCCC мінус GGGG, в.п.")
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=ink, length=0, pad=5)
    ax.set_facecolor("#F2F6F7")
    ax.axhspan(-10, 10, color="white")
    ax.axvspan(-10, 10, color="white")
    for v in (-10, 0, 10):
        opts = dict(color="#78909C", lw=.8, ls="--" if v else "-")
        ax.axhline(v, **opts)
        ax.axvline(v, **opts)
    for base, sub in matched.groupby("base"):
        ax.scatter(sub.HG002, sub.HG003, s=22, color=colors[base], alpha=.69,
                   edgecolors="white", linewidths=.35, label=f"Референс {base*4}")
    for sign, x, y, align, base in [(1, 13, 70, "left", "CCCC"), (-1, -13, -71, "right", "GGGG")]:
        n = ((sign * matched.HG002 >= 10) & (sign * matched.HG003 >= 10)).sum()
        ax.text(x, y, f"{base} в обох · {n}", color=ink, weight="bold", ha=align)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    fig.text(.055, .076, "Додатні значення означають більше однобазових делецій в орієнтації CCCC.",
             fontsize=10, color=ink)
    fig.text(.055, .04, "Пунктир — пороги ±10 в.п. Білі смуги — нижче порога принаймні в одного донора.",
             fontsize=10, color=ink)
    fig.savefig(OUT / "paired.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
