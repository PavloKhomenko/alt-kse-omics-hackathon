"""Exploratory, offline comparisons. Run hg002_repeats.py first for the repeat analysis."""
import json
import math
import re
from collections import defaultdict

import numpy as np
import pandas as pd
import pysam
from sklearn.model_selection import GroupKFold

import unexpected_instability as prior
from hg002_repeats import KEY, OUT, RUNS, cohort, pilot
from homopolymer_features import SEQUENCE, training_features, verify_frozen_baseline
from homopolymer_metrics import top_weights

TABLES = {
    "HiQ": ("ampliseqexome_germline_p1_hiq_motifset.txt",
            "1355d6e8b59a028f30609e0da4f8c83f4f634e32d29cc794d7a400977dc4a32c"),
    "ProtonI": ("motifset.txt", "6317f8aec492d01354269bf49946b4e1bd90041d090bc81809fb49d9d0db8324"),
}
SOURCE = "https://raw.githubusercontent.com/iontorrent/TS/master/plugin/variantCaller/share/TVC/sse/"
RESULTS = OUT.parent
STRATEGIES = ["M0", "G", "M1", "M2", "M3"]


def patterns(path, pin):
    if pilot.digest(path) != pin:
        raise ValueError(f"Changed motif table {path}")
    groups = defaultdict(dict)
    for i, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        token = line.split()[0]
        match = re.fullmatch(r"([ACGT.]*)([ACGT])([1-9][0-9]*)([ACGT.]*)", token)
        if not match:
            raise ValueError(f"Malformed pattern at {path}:{i}")
        left, base, length, right = match.groups()
        if int(length) == 4:
            if max(len(left), len(right)) > 10:
                raise ValueError(f"Pattern exceeds available context at {path}:{i}")
            groups[base][token] = re.compile(left.rjust(10, ".") + right.ljust(10, "."))
    return groups


def matches(groups, left, base, right):
    if not re.fullmatch("[ACGT]{10}", left) or not re.fullmatch("[ACGT]{10}", right):
        raise ValueError("Invalid flank context")
    context = left + right
    comp = str.maketrans("ACGT", "TGCA")
    return tuple(sum(bool(p.fullmatch(seq)) for p in groups.get(b, {}).values())
                 for b, seq in [(base, context), (base.translate(comp), context.translate(comp)[::-1])])


def attach(data, groups):
    pairs = [matches(groups, r.left_flank, r.base, r.right_flank) for r in data.itertuples()]
    return data.assign(forward=[p[0] for p in pairs], reverse=[p[1] for p in pairs])


def forest(data, extra=()):
    if data.groupby("amplicon").fold.nunique().ne(1).any():
        raise ValueError("Amplicon overlap")
    pred = pd.Series(index=data.index, dtype=float)
    for fold, test in data.groupby("fold"):
        train = data[data.fold.ne(fold)]
        y = train.tumor.to_numpy()
        _, values = next(prior.estimate(train, test, y, y >= .10, SEQUENCE + extra, {"forest"}))
        pred.loc[test.index] = values
    if pred.isna().any():
        raise ValueError("Missing prediction")
    return pred


def amp_hits(data, values):
    # Expected distinct positive amplicons under uniform sampling at the tied boundary.
    cutoff = np.sort(values)[-20]
    above, tied = values > cutoff, values == cutoff
    n, k = int(tied.sum()), 20-int(above.sum())
    total = 0.
    for _, part in data[data.positive].groupby("amplicon"):
        m = int(tied.loc[part.index].sum())
        total += 1. if above.loc[part.index].any() else 1-math.comb(n-m, k)/math.comb(n, k)
    return total


def metric(data, name):
    scores = data[name]
    m = prior.summarize(data, scores)
    return dict(strategy=name, **m, false_reviews=20-m["hits20"], amps20=amp_hits(data, scores))


def rank(frame, tables):
    short = frame[frame.ref_length.eq(4)].copy()
    short["positive"] = short.tumor.ge(.1)
    short["M0"] = 0.
    short["G"] = short.base.eq("G").astype(float)
    short["M1"] = forest(short)
    old = pd.read_csv(RESULTS / "unexpected/scores.tsv", sep="\t").query("scenario == 'short10'")
    check = short.merge(old[KEY+["forest_seq"]], on=KEY, how="left", validate="one_to_one")
    np.testing.assert_allclose(check.M1, check.forest_seq, atol=1e-12, rtol=0)
    if (len(short), short.positive.sum(), metric(short, "M1")["hits20"]) != (295, 6, 3):
        raise ValueError("Unexpected cohort or baseline")
    scores, metrics, groups = [], [], {}
    for table, patterns_ in tables.items():
        data = attach(short, patterns_).assign(table=table)
        data["M2"] = data[["forward", "reverse"]].max(axis=1)
        data["M3"] = forest(data, ("forward", "reverse"))
        for subset, sub in [("all", data), ("G4", data[data.base.eq("G")])]:
            for name in STRATEGIES:
                metrics.append(dict(table=table, subset=subset, **metric(sub, name)))
                data.loc[sub.index, f"{name}_{subset}_weight"] = top_weights(sub[name].to_numpy(), 20)
        scores.append(data)
        groups[table] = data
    return pd.concat(scores), pd.DataFrame(metrics), groups


def regroup(frame, groups):
    rows = []
    for seed in range(prior.SEED, prior.SEED+20):
        folds = pd.Series(index=frame.index, dtype=int)
        for fold, (_, idx) in enumerate(GroupKFold(5, shuffle=True, random_state=seed).split(
                frame, groups=frame.amplicon)):
            folds.iloc[idx] = fold
        seq = forest(next(iter(groups.values())).assign(fold=folds))
        for table, data in groups.items():
            sub = data.assign(fold=folds, M1=seq)
            sub["M3"] = forest(sub, ("forward", "reverse"))
            m1, m3 = metric(sub, "M1"), metric(sub, "M3")
            rows.append(dict(seed=seed, table=table, seq=m1["hits20"], combined=m3["hits20"],
                             delta=m3["hits20"]-m1["hits20"], seq_amps=m1["amps20"],
                             combined_amps=m3["amps20"]))
    return pd.DataFrame(rows)


def inputs():
    tables = {k: patterns(pilot.ROOT / "work/ml-review/sse" / name, pin)
              for k, (name, pin) in TABLES.items()}
    frame = training_features(RESULTS / "warmup_homopolymers.tsv", RESULTS / "giab/folds.tsv")
    verify_frozen_baseline(frame)
    return frame, tables


def strand(data):
    out = data.copy()
    f, r = out.forward.gt(0), out.reverse.gt(0)
    out["direction"] = np.select([f & r, f, r], ["both", "forward", "reverse"], default="none")
    diff = 100 * (out.af_f_median - out.af_r_median)
    out["forward_minus_reverse_pp"] = diff
    out["agreement_pp"] = diff.where(f, -diff).where(f ^ r)
    out["agreement"] = np.select(
        [diff.isna(), ~(f ^ r), diff.eq(0), out.agreement_pp.gt(0)],
        ["missing", "ambiguous", "tie", "agree"], default="disagree")
    return out


def strand_stats(scores):
    stats = pd.read_csv(RESULTS / "hp_cohort_stats.tsv", sep="\t")
    deletions = stats.query("group == 'tumor' and length == 3 and ref_length == 4")
    joined = scores.merge(deletions[KEY+["af_f_median", "af_r_median"]], on=KEY,
                          how="left", validate="many_to_one")
    data = strand(joined)
    rows = []
    for subset, d in [("all", data), ("below", data[~data.positive])]:
        for (table, direction), s in d.groupby(["table", "direction"]):
            n = s.agreement.value_counts()
            rows.append(dict(table=table, subset=subset, direction=direction, n=len(s),
                             **{k: n.get(k, 0) for k in ["agree","disagree","tie","missing","ambiguous"]},
                             median_pp=s.agreement_pp.dropna().median() if s.agreement_pp.notna().any() else np.nan,
                             median_f_minus_r=s.forward_minus_reverse_pp.median(),
                             reverse_higher=s.forward_minus_reverse_pp.lt(0).sum()))
    return data, pd.DataFrame(rows)


def recurrence(values):
    complete = values.notna().all(axis=1)
    return values.ge(.10).sum(axis=1).where(complete).astype("Int64")


def repeats(tables):
    runs = pd.read_csv(OUT / "runs.tsv", sep="\t", converters={"instability": lambda value: float(value) if value else np.nan})
    sites = cohort()[KEY+["window", "base"]].copy()
    labels = ["SRR1767406", *RUNS]
    values = runs.pivot(index=KEY, columns="run", values="instability")
    if (len(runs) != 4*len(sites) or set(values.columns) != set(labels)
            or not values.index.equals(sites.set_index(KEY).sort_index().index)
            or not runs.qc.eq("eligible").equals(runs.instability.notna())):
        raise ValueError("Incomplete HG002 measurement grid")
    first = values[labels[0]]
    if first.isna().any() or first.ge(.10).sum() != 126:
        raise ValueError("Unexpected first run")
    pairs = []
    for run in RUNS:
        other = values[run].dropna()
        origin = first.loc[other.index]
        high = origin.ge(.10)
        pairs.append(dict(run=run, n=len(other), missing=len(first)-len(other),
                          rho=origin.rank().corr(other.rank()), first_high=high.sum(),
                          repeated=other[high].ge(.10).sum(), first_low=(~high).sum(),
                          new_high=other[~high].ge(.10).sum(),
                          median_abs_delta_pp=(other-origin).abs().median()*100))
    sites = sites.join(recurrence(values).rename("high_runs"), on=KEY)
    with pysam.FastaFile(str(pilot.FASTA)) as fa:
        sites["left_flank"] = [fa.fetch(r.chrom, r.start-10, r.start).upper() for r in sites.itertuples()]
        sites["right_flank"] = [fa.fetch(r.chrom, r.end, r.end+10).upper() for r in sites.itertuples()]
    results, counts = [], []
    for table, groups in tables.items():
        d = attach(sites, groups).assign(table=table)
        d["matched"] = (d.forward + d.reverse).gt(0)
        results.append(d)
        for base, block in [("all", d), *d.groupby("base")]:
            for matched, subset in block.groupby("matched"):
                v = subset.high_runs
                counts.append(dict(table=table, base=base, matched=matched, n=len(v),
                                   complete=v.count(), missing=v.isna().sum(), zero=v.eq(0).sum(),
                                   once=v.eq(1).sum(), twice=v.eq(2).sum(), recurrent=v.ge(3).sum(),
                                   four=v.eq(4).sum()))
    return pd.concat(results), pd.DataFrame(pairs), pd.DataFrame(counts)


def save(name, frame):
    frame.to_csv(OUT / (name + ".tsv"), sep="\t", index=False, float_format="%.12g")


def main():
    frame, tables = inputs()
    scores, metrics, groups = rank(frame, tables)
    scores, directions = strand_stats(scores)
    sites, pairs, counts = repeats(tables)
    folds = []
    for (table, fold), part in scores.groupby(["table", "fold"]):
        for strategy in STRATEGIES:
            weights = top_weights(part[strategy].to_numpy(), 4)
            folds.append(dict(table=table, fold=fold, strategy=strategy, n=len(part),
                              positives=part.positive.sum(), hits4=weights @ part.positive.to_numpy()))
    sensitivity = regroup(frame, groups)
    save("fold_metrics", pd.DataFrame(folds))
    for name, data in [("scores", scores), ("metrics", metrics), ("regrouping", sensitivity),
                       ("strand", directions), ("recurrence", sites), ("pairs", pairs),
                       ("recurrence_counts", counts)]:
        save(name, data)
    paths = ["giab/folds.tsv", "warmup_homopolymers.tsv", "unexpected/scores.tsv",
             "hp_cohort_stats.tsv", "motifs/cohort.tsv", "motifs/runs.tsv", "motifs/ranges.json"]
    provenance = dict(sha256={p: pilot.digest(RESULTS / p) for p in paths},
                      tables={k: dict(url=SOURCE+f, sha256=h) for k,(f,h) in TABLES.items()},
                      first_run=pilot.BAM, reference="hg19", seeds=list(range(2026,2046)))
    (OUT / "inputs.json").write_text(json.dumps(provenance, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
