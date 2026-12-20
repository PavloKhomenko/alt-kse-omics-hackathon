"""Summarize PRJEB20222 coverage and transfer of fixed ALT results."""

import argparse
import csv
import json
from collections import defaultdict
from fractions import Fraction
from math import isfinite
from pathlib import Path
from statistics import median

import numpy as np

from homopolymer_metrics import top_weights
from prjeb_input import selected


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
WORK = ROOT / "work" / "prjeb20222"
OUTPUT = RESULTS / "prjeb20222"
LOCUS = ("chrom", "start", "end")
COUNT_FIELDS = ("dp_f", "dp_r", "del_f", "del_r", "nonref")
STRATEGIES = ("combined", "base_rate")
MIN_STRAND = 25
MIN_DEPTH = 100
MIN_SAMPLES = 10
THRESHOLD = Fraction(1, 10)
BUDGET = 20


def read_tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def locus(row):
    return row["chrom"], int(row["start"]), int(row["end"])


def index_loci(rows):
    indexed = {locus(row): row for row in rows}
    if len(indexed) != len(rows):
        raise ValueError("Duplicate locus in ALT input")
    return indexed


def read_counts(path, sites, expected_runs=None):
    runs = defaultdict(set)
    counts = defaultdict(list)
    for row in read_tsv(path):
        run, key = row["run_accession"], locus(row)
        if not run or key not in sites or key in runs[run]:
            raise ValueError(f"Invalid or duplicate run/locus in {path}: {run}, {key}")
        dp_f, dp_r, del_f, del_r, nonref = (int(row[name]) for name in COUNT_FIELDS)
        if not (0 <= del_f <= dp_f and 0 <= del_r <= dp_r
                and del_f + del_r <= nonref <= dp_f + dp_r):
            raise ValueError(f"Inconsistent counts in {path}: {run}, {key}")
        runs[run].add(key)
        counts[key].append((dp_f, dp_r, del_f, del_r, nonref))
    if expected_runs is not None and set(runs) != expected_runs:
        raise ValueError("Counted runs disagree with selected manifest")
    if not runs or any(len(keys) != len(sites) for keys in runs.values()):
        raise ValueError(f"Expected a complete run × ALT locus table in {path}, including zeroes")
    return len(runs), counts


def coordinates(key, site):
    return dict(zip(LOCUS, key), gene=site["gene"], base=site["base"], ref_length=key[2] - key[1])


def summarize(total, counts, sites, hits, frozen):
    coverage, directional, scored = [], [], []
    for key, site in sites.items():
        location = coordinates(key, site)
        rows = counts[key]
        depth = [fwd + rev for fwd, rev, *_ in rows]
        both = [row for row in rows if min(row[:2]) >= MIN_STRAND]
        fractions = [Fraction(row[-1], dp) for row, dp in zip(rows, depth) if dp >= MIN_DEPTH]
        coverage.append(dict(
            **location, samples=total, covered=sum(dp > 0 for dp in depth),
            strand_eligible=len(both), depth100=len(fractions), median_depth=median(depth),
        ))
        if key in hits:
            hit = hits[key]
            alt_blood, alt_tumor = float(hit["blood"]), float(hit["tumor"])
            if alt_blood * alt_tumor <= 0:
                raise ValueError(f"ALT directions disagree at {key}")
            deltas = [
                Fraction(del_r, dp_r) - Fraction(del_f, dp_f) for dp_f, dp_r, del_f, del_r, _ in both
            ]
            delta = median(deltas) if deltas else None
            status = "insufficient_samples"
            if len(deltas) >= MIN_SAMPLES:
                status = "below_threshold"
                if abs(delta) >= THRESHOLD:
                    status = "replicated" if (delta > 0) == (alt_blood > 0) else "opposite"
            directional.append(dict(
                **location, samples=total, eligible=len(deltas), alt_blood_delta_pp=alt_blood,
                alt_tumor_delta_pp=alt_tumor, median_delta_pp=float(100 * delta) if deltas else None,
                status=status,
            ))
        if key in frozen:
            fraction = median(fractions) if fractions else None
            scores = {name: float(frozen[key][name]) for name in STRATEGIES}
            if not all(isfinite(score) for score in scores.values()):
                raise ValueError(f"Invalid frozen ALT score at {key}")
            scored.append(dict(
                **location, covered=coverage[-1]["covered"], eligible_samples=len(fractions),
                median_nonref_fraction=float(fraction) if fractions else None,
                positive=int(fraction >= THRESHOLD) if len(fractions) >= MIN_SAMPLES else None,
                **scores,
            ))

    eligible = [row for row in scored if row["positive"] is not None]
    labels = np.array([row["positive"] for row in eligible])
    ranking = []
    for name in STRATEGIES:
        hits20 = None
        if len(eligible) >= BUDGET:
            values = np.array([row[name] for row in eligible])
            hits20 = float(top_weights(values, BUDGET) @ labels)
        ranking.append(dict(
            strategy=name, frozen_loci=len(scored), covered_loci=sum(row["covered"] > 0 for row in scored),
            eligible_loci=len(eligible), positives=int(labels.sum()), budget=BUDGET, hits_at_20=hits20,
        ))
    return dict(coverage=coverage, directional=directional, ranking_loci=scored, ranking=ranking)


STATUS_UK = {
    "insufficient_samples": "бракує зразків",
    "below_threshold": "модуль Δ < 10 в.п.",
    "opposite": "протилежний напрямок",
    "replicated": "відтворено",
}


def display(value):
    return "н/д" if value is None else f"{value:.2f}"


def report(phases, gate):
    lines = [
        "# Перенесення результатів ALT на PRJEB20222",
        "",
        "Порівнюємо технічні характеристики Ion PGM для локусів ALT hg19. Координати в таблицях "
        "починаються від нуля, права межа виключена. Один обраний запуск відповідає одному "
        "ідентифікатору зразка. Відмінності між праймерами, FFPE, можливі зв’язки між зразками "
        "та ефекти запуску обмежують інтерпретацію. Результати описові.",
        "",
        "Δ — медіана різниць частки однонуклеотидних делецій між зворотними й прямими прочитаннями "
        "в межах кожного зразка (в.п.). Для цього порівняння потрібно ≥25 прочитань на кожному "
        "напрямку. Відтворення потребує ≥10 зразків, того самого знака, що в обох когортах ALT, "
        "і |Δ| ≥10 в.п. Показуємо описову медіану й за меншої кількості придатних зразків.",
        "",
        "Рейтинг обмежено чотиримерами з фіксованими оцінками ALT і ≥10 зразками "
        "з сумарною глибиною ≥100. Позитивний локус має медіанну частку нереференсних "
        "прочитань ≥10%. Для однакових балів на межі топ-20 розподіляємо решту місць "
        "рівномірно. Оцінки ALT використано без перенавчання.",
        "",
    ]
    if gate is not None:
        samples = gate["pilot_samples"]
        hits = gate["min_hits"]
        depth = gate["min_strand_depth"]
        minimum = gate["min_passing_samples"]
        decision = "поріг виконано" if gate["expand"] else "поріг розширення не виконано"
        lines.extend([
            f'За покриттям пілоту {decision}. Принаймні {hits} з дев’яти локусів мали ≥{depth} '
            f'прочитань на кожному напрямку у {gate["site_gate_samples"]}/{samples} зразків. '
            f'Таке покриття RET прочитаннями, що охоплюють rs1800861, було у '
            f'{gate["ret_gate_samples"]}/{samples} зразків. Для розширення потрібно ≥{minimum} '
            f'зразків за будь-яким із двох критеріїв. [Рішення за покриттям](gate.json) · '
            f'[Маніфест запусків і пілотних зразків](manifest.tsv)',
            "",
        ])
    if "full" in phases:
        lines.extend(["Повна серія включає пілотні зразки.", ""])
    for stage, tables in phases.items():
        coverage, directional = tables["coverage"], tables["directional"]
        samples = coverage[0]["samples"]
        observed = sum(row["covered"] > 0 for row in coverage)
        strand = sum(row["strand_eligible"] >= MIN_SAMPLES for row in coverage)
        ranked_depth = sum(row["depth100"] >= MIN_SAMPLES for row in coverage)
        eligible = sum(row["eligible"] >= MIN_SAMPLES for row in directional)
        replicated = sum(row["status"] == "replicated" for row in directional)
        label = "Пілот" if stage == "pilot" else "Повна серія"
        lines.extend([
            f"## {label}",
            "",
            f"Зразки — {samples}. Є прочитання у {observed} з {len(coverage)} локусів. "
            f"Поріг покриття для Δ виконано у {strand} локусах, а поріг сумарної глибини "
            f"для рейтингу — у {ranked_depth} локусах по всій панелі. "
            f"[Покриття]({stage}_transfer_coverage.tsv)",
            "",
            (f"Із {len(directional)} локусів ALT із сильною асиметрією оцінено {eligible}. "
             f"Кількість відтворених локусів — {replicated}. " if eligible else
             "Для оцінки відтворення бракує зразків. ") + f"[Напрямок делецій]({stage}_directional.tsv)",
            "",
            "| Локус | Придатні зразки | ALT кров, Δ | ALT пухлини, Δ | PRJEB20222, Δ | Результат |",
            "|---|---:|---:|---:|---:|---|",
        ])
        for row in directional:
            label = f'{row["gene"]} {row["chrom"]}:{row["start"]}'
            lines.append(
                f'| {label} | {row["eligible"]}/{samples} | {display(row["alt_blood_delta_pp"])} | '
                f'{display(row["alt_tumor_delta_pp"])} | {display(row["median_delta_pp"])} | '
                f'{STATUS_UK[row["status"]]} |'
            )

        combined, base_rate = tables["ranking"]
        lines.extend([
            "",
            f'Фіксовані оцінки є для {combined["frozen_loci"]} локусів ALT, з яких '
            f'{combined["covered_loci"]} мають покриття. Кількість придатних локусів — '
            f'{combined["eligible_loci"]}, позитивних — {combined["positives"]}. '
            f'[Локуси рейтингу]({stage}_ranking_loci.tsv)',
            "",
        ])
        if combined["hits_at_20"] is None:
            lines.append("Порівняння топ-20 недоступне через брак придатних локусів.")
        else:
            lines.append(
                f'Очікувані позитивні локуси в топ-20. `combined` — {display(combined["hits_at_20"])}, '
                f'`base_rate` — {display(base_rate["hits_at_20"])}.'
            )
        lines.extend(["", f"[Метрики рейтингу]({stage}_ranking.tsv)", ""])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("pilot", "full"))
    args = parser.parse_args()

    sites = index_loci(read_tsv(RESULTS / "hp_site_qc.tsv"))
    hits = index_loci(read_tsv(RESULTS / "strand_by_length" / "four_mer_hits.tsv"))
    frozen = index_loci(read_tsv(RESULTS / "recurrence" / "alt_scores.tsv"))
    if len(sites) != 448 or len(hits) != 9 or not frozen:
        raise ValueError("Expected 448 ALT sites, nine directional hits and frozen rankings")
    if not hits.keys() <= sites.keys() or not frozen.keys() <= sites.keys():
        raise ValueError("ALT hits and frozen scores must match ALT panel loci")
    if any(end - start != 4 for _, start, end in hits.keys() | frozen.keys()):
        raise ValueError("ALT hits and frozen scores must be four-mers")

    stages = ("pilot", "full") if args.stage == "full" else ("pilot",)
    phases = {}
    for stage in stages:
        expected = {r["run_accession"] for r in selected(stage)}
        total, counts = read_counts(WORK / f"{stage}_counts.tsv", sites, expected)
        phases[stage] = summarize(total, counts, sites, hits, frozen)
    gate_path = OUTPUT / "gate.json"
    gate = json.loads(gate_path.read_text()) if gate_path.is_file() else None
    markdown = report(phases, gate)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for stage, tables in phases.items():
        for name, rows in tables.items():
            if name == "coverage":
                name = "transfer_coverage"
            write_tsv(OUTPUT / f"{stage}_{name}.tsv", rows)
    (OUTPUT / "transfer.md").write_text(markdown, encoding="utf-8")


if __name__ == "__main__":
    main()
