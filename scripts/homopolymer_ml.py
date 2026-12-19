"""Train, score and evaluate the ALT homopolymer models offline."""

import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform

import joblib
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from homopolymer_features import (
    GEOMETRY, KEY, SCHEMA_VERSION, SITE, read_design, read_tsv, schema,
    training_features, verify_frozen_baseline,
)
from homopolymer_metrics import permutation_importance, strategy_scores
from homopolymer_models import (
    BASELINE, best, configuration, fit, fit_outer_fold, inner_scores, inner_splits,
    predict, prediction_rows, split_provenance,
)

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
GIAB = RESULTS / "giab"
FOLDS = GIAB / "folds.tsv"
DESIGN = RESULTS / "warmup_homopolymers.tsv"
OUTPUT = RESULTS / "ml"
MODEL_DIR = ROOT / "work" / "ml"


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def save_json(data, path):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def save_tsv(rows, path):
    rows.to_csv(path, sep="\t", index=False, float_format="%.17g")


def pilot_manifest():
    run = json.loads((GIAB / "run.json").read_text())
    if run["status"] != "complete" or run["donor"] != "HG002":
        raise ValueError("Expected the completed HG002 pilot manifest")
    for path, original in run["frozen"].items():
        if sha256(GIAB / path) != original:
            raise ValueError(f"Changed frozen pilot input: {path}")
    return run


def persist_model(model, frame, support, model_dir, dependencies, source_hashes):
    model_dir.mkdir(parents=True, exist_ok=True)
    model.update(schema_version=SCHEMA_VERSION, support=support)
    model_path = model_dir / "model.joblib"
    joblib.dump(model, model_path)
    reloaded = joblib.load(model_path)
    np.testing.assert_allclose(predict(model, frame)[0], predict(reloaded, frame)[0], atol=1e-12, rtol=0)
    metadata = dict(version=SCHEMA_VERSION, schema=schema(), training_support=support,
                    model=model["candidate"], baseline_map=model["medians"], model_sha256=sha256(model_path),
                    dependencies=dependencies, source_sha256=source_hashes, reload_atol=1e-12)
    save_json(metadata, model_dir / "model.json")
    return metadata


def train(out_dir, model_dir):
    pilot_manifest()
    source_hashes = {str(path.relative_to(ROOT)): sha256(path) for path in (DESIGN, FOLDS)}
    env = dict(python=platform.python_version())
    env.update({package: version(package)
                for package in ("numpy", "pandas", "scipy", "scikit-learn", "joblib", "threadpoolctl")})
    frame = training_features(DESIGN, FOLDS)
    baseline_mae = verify_frozen_baseline(frame)
    feature_contract = schema()
    out_dir.mkdir(parents=True, exist_ok=True)
    save_tsv(frame[KEY + ["left_flank", "right_flank", "crosses_edge", *GEOMETRY]], out_dir / "features.tsv")
    save_json(feature_contract, out_dir / "feature_schema.json")
    save_json(configuration(), out_dir / "configuration.json")

    predictions, importances, split_log = [], [], {}
    for fold in range(5):
        print(f"Fitting outer fold {fold + 1}/5", flush=True)
        train_rows = frame[frame.fold.ne(fold)]
        test_rows = frame[frame.fold.eq(fold)]
        estimates, ablation_model, provenance = fit_outer_fold(train_rows, test_rows[list(GEOMETRY)])
        predictions.append(prediction_rows(test_rows, estimates, provenance))
        importances.append(permutation_importance(ablation_model, test_rows, fold))
        split_log[str(fold)] = provenance
    predictions = pd.concat(predictions, ignore_index=True)
    save_tsv(predictions, out_dir / "predictions.tsv")
    metrics = strategy_scores(predictions, "tumor")
    save_tsv(metrics, out_dir / "metrics.tsv")
    save_tsv(metrics[metrics.strategy.str.startswith("ablation_")], out_dir / "ablations.tsv")
    perm = pd.concat(importances, ignore_index=True)
    save_tsv(perm.groupby(["fold", "block", "n"], as_index=False).mae_delta_pp
             .agg(["mean", "std"]).rename(columns={"mean": "mae_delta_pp", "std": "repeat_sd_pp"}),
             out_dir / "importances.tsv")

    print("Selecting and fitting the final ALT model", flush=True)
    splits = inner_splits(frame)
    scores = inner_scores(frame, splits)
    choice = best(scores, scores)
    model = fit(frame, choice)
    learned_choice = best(scores, [candidate for candidate in scores if candidate != BASELINE])
    learned = model if choice == learned_choice else fit(frame, learned_choice)
    split_log["final"] = {
        **split_provenance(frame, splits),
        "selected": model["candidate"], "inner_mae_pp": 100 * scores[choice],
        "learned": learned["candidate"], "learned_inner_mae_pp": 100 * scores[learned_choice],
    }
    support_by_length = frame.groupby("ref_length").agg(loci=("start", "size"), amplicons=("amplicon", "nunique"))
    support = {int(length): {"loci": int(row.loci), "amplicons": int(row.amplicons)}
               for length, row in support_by_length.iterrows()}
    save_json(persist_model(model, frame, support, model_dir, env, source_hashes), out_dir / "model.json")
    save_json(persist_model(learned, frame, support, model_dir / "learned", env, source_hashes),
              out_dir / "learned.json")
    save_json(split_log, out_dir / "splits.json")
    for path, digest in source_hashes.items():
        if sha256(ROOT / path) != digest:
            raise ValueError(f"Source changed during training: {path}")
    saved = ("configuration.json", "feature_schema.json", "features.tsv", "splits.json", "predictions.tsv")
    run = dict(version=SCHEMA_VERSION, seed=configuration()["seed"], dependencies=env,
               baseline_mae_pp=baseline_mae, n=len(frame), amplicons=frame.amplicon.nunique(),
               source_sha256=source_hashes, frozen_sha256={name: sha256(out_dir / name) for name in saved})
    save_json(run, out_dir / "run.json")
    print(metrics.loc[metrics.stratum.eq("pooled"), ["strategy", "mae_pp", "spearman", "recall_at_20"]]
          .to_string(index=False))


def score_rows(model, design):
    if model["schema_version"] != SCHEMA_VERSION:
        raise ValueError("Unsupported fitted feature schema version")
    scored = design[KEY + ["base", "ref_length"]].copy()
    supported_lengths = list(model["support"])
    supported = design.ref_length.between(min(supported_lengths), max(supported_lengths))
    scored["support_status"] = np.select(
        [design.crosses_edge, ~supported], ["crosses_amplicon_edge", "unsupported_length"],
        default="supported",
    )
    scored["prediction"] = np.nan
    scored["extrapolated"] = False
    valid = scored.support_status.eq("supported")
    if valid.any():
        values, extrapolated = predict(model, design.loc[valid])
        scored.loc[valid, "prediction"] = values
        scored.loc[valid, "extrapolated"] = extrapolated
    return scored


def score(input_path, output_path, model_dir):
    metadata = json.loads((model_dir / "model.json").read_text())
    path = model_dir / "model.joblib"
    if sha256(path) != metadata["model_sha256"]:
        raise ValueError("Model artifact checksum mismatch")
    save_tsv(score_rows(joblib.load(path), read_design(input_path)), output_path)


def transfer(out_dir):
    freeze = json.loads((out_dir / "run.json").read_text())
    for file, digest in freeze["frozen_sha256"].items():
        if sha256(out_dir / file) != digest:
            raise ValueError(f"Changed frozen ALT output: {file}")
    for file, digest in freeze["source_sha256"].items():
        if sha256(ROOT / file) != digest:
            raise ValueError(f"Changed ALT training input: {file}")
    pilot = pilot_manifest()
    intervals_path = GIAB / "intervals.tsv"
    if sha256(intervals_path) != pilot["intervals_sha256"]:
        raise ValueError("Changed HG002 pilot intervals")
    external = read_tsv(intervals_path)
    valid = (external.reason.eq("eligible") & external.genotype.eq("reference")
             & external.status.eq("usable") & external.confident & external.external.notna())
    if valid.sum() != 287:
        raise ValueError("Expected 287 eligible, measured HG002 loci")
    external = external.assign(hg002=external.external.where(valid))
    predictions = read_tsv(out_dir / "predictions.tsv")
    joined = predictions.merge(external[SITE + ["hg002", "reason"]], on=SITE, validate="many_to_one")
    strategies = ["baseline", "sequence_only", "sequence_learned", "ablation_sequence"]
    shared = joined.loc[joined.hg002.notna() & joined.strategy.isin(strategies)]
    if shared.groupby("strategy").size().to_dict() != dict.fromkeys(strategies, 287):
        raise ValueError("Expected 287 shared HG002 loci for each transfer strategy")
    shared = shared.rename(columns={"tumor": "alt_shared"})
    save_tsv(pd.concat([strategy_scores(shared, target, stratified=False) for target in ("alt_shared", "hg002")],
                       ignore_index=True), out_dir / "transfer.tsv")
    g4 = joined.base.eq("G") & joined.ref_length.eq(4) & joined.tumor.ge(.1)
    cases = joined.loc[g4 | joined.ref_length.eq(8)].copy()
    cases["case"] = np.where(cases.ref_length.eq(8), "eight_mer", "exploratory_g4")
    cases["error_pp"] = 100 * (cases.prediction - cases.tumor)
    cases = cases.rename(columns={"hg002": "external"})
    save_tsv(cases, out_dir / "cases.tsv")
    save_json(dict(retrospective=True, donor="HG002", shared_sites=287, independent_validation=False,
                   hg005_used=False, pilot_frozen_sha256=pilot["frozen"],
                   pilot_intervals_sha256=pilot["intervals_sha256"],
                   alt_frozen_sha256=freeze["frozen_sha256"]), out_dir / "transfer.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    training = commands.add_parser("train")
    training.add_argument("--out-dir", type=Path, default=OUTPUT)
    training.add_argument("--model-dir", type=Path, default=MODEL_DIR)
    retrospective = commands.add_parser("transfer")
    retrospective.add_argument("--out-dir", type=Path, default=OUTPUT)
    inference = commands.add_parser("score", help="load a trusted local model and score design-only TSV rows")
    inference.add_argument("input", type=Path)
    inference.add_argument("output", type=Path)
    inference.add_argument("--model-dir", type=Path, default=MODEL_DIR)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        if args.command == "train":
            train(args.out_dir, args.model_dir)
        elif args.command == "transfer":
            transfer(args.out_dir)
        else:
            score(args.input, args.output, args.model_dir)


if __name__ == "__main__":
    main()
