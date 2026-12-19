"""Offline chromosome-held-out HG002 recurrence and retrospective ALT ranking."""
import argparse
import hashlib
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import sklearn
from sklearn.metrics import average_precision_score

from homopolymer_metrics import top_weights
from recurrence_data import RUNS as RUN_IDS, load_alt, load_hg
from recurrence_metrics import evaluate
from recurrence_models import STRATEGIES, configuration, fit_models, held_out, predict_models

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/recurrence"
INPUT = ROOT / "results/motifs"
RUNS = list(RUN_IDS)
KEY = ["chrom", "start", "end"]
MODELS = list(STRATEGIES)
ALT_SHA256 = "80b9f0c6e5641c5b395b0307e8e741e6e48e0da4aa6e4deea206c274f96ea76e"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_table(name, data):
    data.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.15g")


def write_json(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)+"\n")


def labels(events):
    """Identify only outcomes forced by observed events and possible missing events."""
    observed = events.sum(axis=1)
    missing = events.isna().sum(axis=1)
    lower = observed.ge(3).astype(float)
    upper = (observed+missing).ge(3).astype(float)
    identified = lower.where(lower.eq(upper))
    return dict(complete=lower.where(missing.eq(0)), identified=identified,
                ambiguous_low=lower, ambiguous_high=upper)


def eligible_for_transfer_study(summary):
    # This exploration rule never suppresses the retrospective ALT comparison.
    return bool(summary.loc["complete", "wins"] >= 10 and
                summary.loc[["complete", "identified"] + ["omit_"+r for r in RUNS],
                            "delta"].gt(0).all())


def hg_evaluation(data):
    events = data[RUNS].astype(float)
    targets = labels(events)
    complete = targets["complete"].notna()
    if (len(events), complete.sum(), targets["complete"].sum(), data.chrom.nunique()) != (964,902,111,19):
        raise ValueError("Unexpected HG002 cohort")
    partial = targets["identified"][~complete]
    if (partial.eq(1).sum(), partial.eq(0).sum(), partial.isna().sum()) != (6,43,13):
        raise ValueError("Unexpected incomplete outcomes")

    design = data.drop(columns=RUNS)
    predictions = held_out(design, targets["complete"])
    outputs = design[KEY+["base"]].join(events).join(pd.DataFrame(targets)).join(predictions)
    outputs["weight20"] = np.nan
    outputs.loc[complete, "weight20"] = top_weights(predictions.loc[complete,"combined"].to_numpy(),20)
    summaries, regions, metrics, omissions = [], [], [], []
    for run in RUNS:
        remaining = events.drop(columns=run)
        targets["omit_"+run] = remaining.sum(axis=1).ge(2).astype(float).where(complete)
    for name, y in targets.items():
        scores = predictions
        if name.startswith("omit_"):
            scores = held_out(design, y)
            omissions.append(design.loc[complete, KEY].join(scores).assign(scenario=name, positive=y))
        scored = design[KEY+["base"]].join(scores).assign(positive=y).dropna(subset=["positive"])
        summary, regional, detail = evaluate(scored)
        summary["omitted_regions"] = ",".join(summary["omitted_regions"])
        summaries.append(dict(scenario=name, **summary))
        regions.append(regional.assign(scenario=name))
        metrics.append(detail.assign(scenario=name))
    tables = dict(hg_scores=outputs, omission_scores=pd.concat(omissions),
                  sensitivity=pd.DataFrame(summaries), regions=pd.concat(regions),
                  metrics=pd.concat(metrics))
    return tables, eligible_for_transfer_study(tables["sensitivity"].set_index("scenario"))


def refit(data):
    y = labels(data[RUNS].astype(float))["complete"].dropna()
    return fit_models(data.drop(columns=RUNS).loc[y.index], y)


def provenance():
    paths = [INPUT / f for f in ("runs.tsv","recurrence.tsv","cohort.tsv")]
    paths += [ROOT / "scripts" / f for f in ("recurrence.py", "recurrence_data.py",
              "recurrence_models.py", "recurrence_metrics.py", "homopolymer_features.py",
              "homopolymer_metrics.py", "hg002_repeats.py", "giab_pilot.py")]
    return dict(sha256={str(p.relative_to(ROOT)):digest(p) for p in paths},
                versions=dict(numpy=np.__version__, pandas=pd.__version__, sklearn=sklearn.__version__,
                              joblib=joblib.__version__),
                configuration=configuration(), split="leave one chromosome out",
                event_threshold=.10, min_events=3, budget=20, seed=2026, draws=2000)


def train():
    data = load_hg()
    tables, promising = hg_evaluation(data)
    fitted = refit(data)
    OUT.mkdir(exist_ok=True)
    for name, frame in tables.items():
        write_table(name, frame)
    write_json("freeze.json", dict(**provenance(), promising=promising,
               fitted_hash=joblib.hash(fitted, hash_name="sha1"),
               outputs={name+".tsv":digest(OUT / (name+".tsv")) for name in tables}))
    print(tables["sensitivity"].to_string(index=False))
    print("HG002 promising:", promising)


def verify(frozen):
    current = json.loads(json.dumps(provenance()))
    if any(frozen.get(k) != v for k,v in current.items()):
        raise ValueError("Frozen HG002 inputs, implementation or settings changed")
    for name, expected in frozen["outputs"].items():
        if digest(OUT / name) != expected:
            raise ValueError(f"Changed frozen output {name}")
    summary = pd.read_csv(OUT / "sensitivity.tsv", sep="\t", index_col="scenario")
    if eligible_for_transfer_study(summary) != frozen["promising"]:
        raise ValueError("Inconsistent HG002 decision")
    # Reconstruct from pinned inputs to avoid distributing serialized Python models.
    model = refit(load_hg())
    if joblib.hash(model, hash_name="sha1") != frozen["fitted_hash"]:
        raise ValueError("Refit disagrees with frozen model")
    return model


def compare_alt(predicted):
    if digest(INPUT / "scores.tsv") != ALT_SHA256:
        raise ValueError("Archived ALT comparison has changed")
    cols = KEY + ["gene", "amplicon", "tumor", "M1", "G", "table"]
    alt = pd.read_csv(INPUT / "scores.tsv", sep="\t", usecols=cols).query("table == 'HiQ'")
    data = predicted.merge(alt, on=KEY, validate="one_to_one", how="outer")
    if len(data) != 295 or data.isna().any().any() or data.tumor.ge(.10).sum() != 6:
        raise ValueError("Unexpected ALT inputs")
    data["positive"] = data.tumor.ge(.10)
    rows = []
    for name in MODELS + ["M1","G"]:
        score = data[name]
        weight = top_weights(score.to_numpy(), 20)
        data[name+"_first"] = score.rank(method="min", ascending=False).astype(int)
        data[name+"_last"] = score.rank(method="max", ascending=False).astype(int)
        data[name+"_weight"] = weight
        hits = float(weight @ data.positive.to_numpy())
        rows.append(dict(strategy=name, ap=average_precision_score(data.positive, score),
                         hits20=hits, precision20=hits/20, recall20=hits/6, false_reviews=20-hits))
    for baseline in ("M1","G"):
        data["delta_"+baseline] = data.combined_weight - data[baseline+"_weight"]
    metrics = pd.DataFrame(rows).set_index("strategy")
    np.testing.assert_allclose(metrics.loc[["M1","G"],"hits20"], [3,120/59])
    return data, metrics


def transfer():
    frozen = json.loads((OUT / "freeze.json").read_text())
    fitted = verify(frozen)
    design = load_alt()
    predicted = design[KEY].join(predict_models(fitted, design))
    data, metrics = compare_alt(predicted)
    advance = frozen["promising"] and metrics.loc["combined","hits20"] > metrics.loc[["M1","G"],"hits20"].max()
    write_table("alt_scores", data)
    write_table("alt_cases", data[data.positive])
    write_table("alt_metrics", metrics.reset_index())
    write_json("transfer.json", dict(freeze_sha256=digest(OUT / "freeze.json"),
               alt_sha256=digest(INPUT / "scores.tsv"), advance=bool(advance)))
    print(metrics.to_string())
    print("Advance to another donor:", bool(advance))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["train","transfer"])
    (train if parser.parse_args().stage == "train" else transfer)()
