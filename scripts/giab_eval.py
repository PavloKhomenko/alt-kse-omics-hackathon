"""Freeze ALT predictions and evaluate aggregate data without network access."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = RES / "giab"
SITE = ["chrom", "start", "end"]
KEY = SITE + ["amplicon", "fold"]


def read(path):
    return pd.read_csv(path, sep="\t")


def save(df, name):
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / name, sep="\t", index=False, float_format="%.10g")


def inventory():
    qc = read(RES / "hp_site_qc.tsv")
    warm = read(RES / "warmup_homopolymers.tsv")
    cols = SITE + ["gene", "amplicon", "base", "ref_length", "status", "reasons"]
    sites = qc[cols].merge(warm[SITE], validate="one_to_one")
    stats = read(RES / "hp_cohort_stats.tsv")
    values = stats[SITE + ["group", "instability"]].drop_duplicates()
    medians = values.pivot(index=SITE, columns="group", values="instability")
    if len(sites) != len(warm) or len(qc) != len(warm):
        raise ValueError("Warm-up and QC inventory differ")
    return sites.join(medians, on=SITE)


def folds(sites):
    df = sites.loc[sites.status == "usable"].copy()
    if df.tumor.isna().any() or df.duplicated(SITE).any():
        raise ValueError("Missing or repeated tumor target")
    sizes = df.groupby("amplicon").size().sort_values(ascending=False, kind="stable")
    loads = [0] * 5
    assignment = {}
    for group, count in sizes.items():
        fold = loads.index(min(loads))
        assignment[group] = fold
        loads[fold] += count
    df["fold"] = df.amplicon.map(assignment)
    for fold in range(5):
        test = df.fold.eq(fold)
        train = df.loc[~test]
        assert not set(train.amplicon).intersection(df.loc[test, "amplicon"])
        med = train.groupby("ref_length").tumor.median()
        nearest = df.loc[test, "ref_length"].map(lambda n: min(med.index, key=lambda k: (abs(k-n), k)))
        df.loc[test, "baseline"] = nearest.map(med)
        df.loc[test, "extrapolated"] = nearest.ne(df.loc[test, "ref_length"])
    return df.sort_values(KEY).reset_index(drop=True)


def validate_predictions(base, pred):
    if len(pred) != len(base) or pred.duplicated(SITE).any():
        raise ValueError("Expected one prediction per usable ALT locus")
    joined = base[KEY].merge(pred, on=KEY, validate="one_to_one")
    if len(joined) != len(base) or not joined.prediction.between(0, 1).fillna(False).all():
        raise ValueError("Invalid prediction or fold")
    if joined.model.isna().any() or joined.model.nunique() != 1 or not joined.features.eq("sequence_only").all():
        raise ValueError("Expected one named sequence-only model")
    for fold, rows in joined.groupby("fold"):
        expected = ",".join(sorted(set(base.loc[base.fold != fold, "amplicon"])))
        if not rows.train_amplicons.eq(expected).all():
            raise ValueError("Training amplicons do not match held-out split")
    return joined


def freeze(path=None):
    base = folds(inventory())
    assert len(base) == 421 and base.amplicon.nunique() == 190
    frozen = OUT / "folds.tsv"
    if (OUT / "run.json").exists():
        raise ValueError("External pilot already started. Keep the original freeze.")
    save(base, frozen.name)
    if path:
        pred = validate_predictions(base, read(path))
        save(pred[KEY + ["model", "features", "train_amplicons", "prediction"]], "predictions.tsv")
    elif (OUT / "predictions.tsv").exists():
        raise ValueError("Unexpected previous predictions")
    print(base.groupby("fold").size())

def metrics(frame, observed, predicted):
    pair = frame[[observed, predicted]].dropna()
    ranks = pair.rank()
    rho = ranks.iloc[:, 0].corr(ranks.iloc[:, 1]) if (ranks.nunique() > 1).all() else np.nan
    return dict(n=len(pair), mae_pp=100*(pair[observed]-pair[predicted]).abs().mean(), spearman=rho)


def paired_ci(df, target):
    error = (df.prediction-df[target]).abs() - (df.baseline-df[target]).abs()
    groups = error.groupby(df.amplicon).agg(["sum", "size"])
    if len(groups) < 2:
        return np.nan, np.nan
    draws = np.random.default_rng(2026).integers(len(groups), size=(1000, len(groups)))
    means = groups["sum"].to_numpy()[draws].sum(axis=1) / groups["size"].to_numpy()[draws].sum(axis=1)
    return np.quantile(100*means, [.025, .975])


def scores(df, complete):
    rows = []
    subsets = [("tumor", "tumor", df)]
    if complete:
        shared = df.dropna(subset=["external"])
        subsets.extend([("tumor_shared", "tumor", shared), ("external", "external", shared)])
    for label, target, part in subsets:
        for source in ["baseline", "prediction"]:
            if source not in part:
                continue
            row = dict(target=label, source=source, **metrics(part, target, source))
            if source == "prediction":
                row["ci_low_pp"], row["ci_high_pp"] = paired_ci(part, target)
            rows.append(row)
    if complete:
        for group in ["tumor", "blood"]:
            rows.append(dict(target="external", source=group, **metrics(df, "external", group)))
    return pd.DataFrame(rows)


def report():
    import json
    import hashlib
    run = json.loads((OUT / "run.json").read_text())
    complete = run["status"] == "complete"
    checks = dict(run["frozen"])
    if complete:
        checks["intervals.tsv"] = run["intervals_sha256"]
    for name, checksum in checks.items():
        if hashlib.sha256((OUT / name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Changed frozen file {name}")
    base = read(OUT / "folds.tsv")
    valid = "predictions.tsv" in checks
    if valid:
        pred = validate_predictions(base, read(OUT / "predictions.tsv"))
        base = base.merge(pred[KEY + ["prediction"]], on=KEY, validate="one_to_one")
    if complete:
        sites = read(OUT / "intervals.tsv")
        if len(sites) != 448 or sites.reason.eq("pending").any():
            raise ValueError("Incomplete inventory")
        base = base.merge(sites[SITE + ["external", "reason"]], on=SITE, validate="one_to_one")
        assert len(base) == 421 and base.external.notna().equals(base.reason.eq("eligible"))
    result = scores(base, complete)
    save(result, "metrics.tsv")
    lines = ["# Переносимість оцінок нестабільності на HG002", "",
             "Порівнюємо один запуск Ion Proton SRR1767406 із груповими медіанами ALT. "
             "Одиниця аналізу — локус. Частка нереференсних довжин обчислена серед врахованих рідів.",
             "", "## Прогноз на відкладених ампліконах", "",
             "У п’яти розбиттях кожен амплікон потрапляє до тесту один раз. Базовий прогноз — "
             "медіана пухлинної нестабільності для тієї ж довжини на тренувальних ампліконах. "
             "MAE подано у відсоткових пунктах. Прочерк означає, що оцінка недоступна.",
             "", f"Додаткова модель — {pred.model.iloc[0]}." if valid else
             "Зовнішніх прогнозів моделі команди немає. Перевагу ML над базовою оцінкою не перевірено.", ""]
    def fmt(x):
        return "—" if pd.isna(x) else f"{x:.3f}"

    def table(rows):
        lines.extend(["| Ціль | Джерело | Локуси | MAE | ρ Спірмена |",
                      "|---|---|---:|---:|---:|"])
        for r in rows.itertuples():
            lines.append(f"| {r.target} | {r.source} | {r.n} | {fmt(r.mae_pp)} | {fmt(r.spearman)} |")
        lines.append("")

    table(result[result.source.isin(["baseline", "prediction"])])
    if valid:
        lines.append("95% інтервали різниці MAE моделі й бази в metrics.tsv отримано за 1000 "
                     "парних повторних вибірок цілих ампліконів. Від’ємна різниця означає меншу похибку моделі.\n")
    if complete:
        lines.extend(["## Збіг на тих самих локусах", "",
                      "Порівнюємо фактичні медіани ALT з HG002. Відсутню медіану групи пропускаємо лише для цієї групи.", ""])
        table(result[result.source.isin(["blood", "tumor"])])
        lines += ["## Відбір", "", "Із 448 локусів 421 придатний за QC ALT. У межах GIAB v4.2.1 разом "
                  "із фланками лежать 414 із них. Далі виключено варіанти HG002 та вимірювання з глибиною "
                  "менше 100 загалом або менше 25 на одному з ланцюгів.", "",
                  "| Результат | Кількість |", "|---|---:|"]
        for reason, n in sites.reason.value_counts().items():
            lines.append(f"| {reason} | {n} |")
        lines += ["", "| Довжина | ALT | HG002 | Спільні з кров’ю |", "|---|---:|---:|---:|"]
        for length, group in base.groupby("ref_length"):
            lines.append(f"| {length} | {len(group)} | {group.external.count()} | "
                         f"{group.dropna(subset=['blood','external']).shape[0]} |")
        lines += ["", "## Короткі G×4 та два амплікони з T×8", "",
                  "Координати від нуля, частки у відсотках. Шість G×4 обрано за пухлинною нестабільністю ≥10% в ALT.", "",
                  "| Ген | Амплікон | Початок | Повтор | Пухлина | Кров | HG002 | Статус |",
                  "|---|---|---|---|---:|---:|---:|---|"]
        cases = base[(base.ref_length.eq(4) & base.base.eq("G") & base.tumor.ge(.1)) | base.ref_length.eq(8)]
        for r in cases.itertuples():
            lines.append(f"| {r.gene} | {r.amplicon} | {r.chrom}:{r.start} | {r.base}×{r.ref_length} | "
                         f"{fmt(100*r.tumor)} | {fmt(100*r.blood)} | {fmt(100*r.external)} | {r.reason} |")
        shared = base.dropna(subset=["external"])
        lines.extend(["", "## Як читати результати", "",
                      "У таблицях tumor — пухлини ALT, blood — кров ALT, external — HG002. "
                      "Рядок tumor_shared показує похибку в ALT на тих самих локусах, які пройшли відбір HG002.",
                      "", f"На {len(shared)} спільних локусах із {shared.amplicon.nunique()} ампліконів "
                      f"HG002 перевищує медіану пухлин ALT у {int(shared.external.gt(shared.tumor).sum())} випадках.",
                      "", "| Довжина | Медіана ALT, % | Медіана HG002, % |", "|---|---:|---:|"])
        for length, group in shared.groupby("ref_length"):
            lines.append(f"| {length} | {100*group.tumor.median():.2f} | {100*group.external.median():.2f} |")
        lines.extend(["", "Для G×4 у TP53 на позиції 7579409 обидві оцінки близькі до 26%. "
                      "Для PDGFRA й короткого повтору PTEN нестабільність у HG002 значно нижча. "
                      "KDR не має достатнього покриття, а друга позиція TP53 та STK11 мають замало "
                      "рідів на одному ланцюгу. За трьома виміряними випадками узагальнювати на всі G×4 зарано.",
                      "", "В обох ампліконах ATM і PTEN усі чотири T×8 мають понад 30% нереференсних "
                      "довжин у HG002. Дві пари сусідніх локусів дають лише дві групи для перевірки переносу.",
                      "", "Довжина допомагає ранжувати ризик, але базовий прогноз із ALT часто занижує "
                      "абсолютний рівень у HG002. Відбір за покриттям, різні панелі, хімія, "
                      "вирівнювання Torrent Suite та minimap2 і порівняння одного донора з медіаною когорти "
                      "обмежують висновки. Причину розбіжностей визначити неможливо. "
                      "Це дослідницька перевірка переносу, яка не оцінює точність виявлення соматичних мутацій."])
    else:
        lines.append("Пілот не завершено. Показники HG002 не розраховано.")
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print(result.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "report"])
    parser.add_argument("--predictions", type=Path)
    args = parser.parse_args()
    if args.action == "freeze":
        freeze(args.predictions)
    else:
        report()
