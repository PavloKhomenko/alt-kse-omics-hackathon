"""Design-time feature contract shared by training and panel scoring."""

from collections import Counter
from itertools import groupby
import math

import numpy as np
import pandas as pd

SITE = ["chrom", "start", "end"]
KEY = SITE + ["amplicon"]
FLANK_SIZE = 10
SCHEMA_VERSION = 1
BASES = "ACGT"
CATEGORICAL = ("base", "left_adjacent", "right_adjacent")
BLOCKS = {
    "length": ("ref_length",),
    "base": ("base",),
    "flanks": ("left_adjacent", "right_adjacent", "flank_gc", "flank_entropy",
               "same_base_density", "longest_neighbor_run"),
    "geometry": ("dist_to_edge",),
}
LENGTH = BLOCKS["length"]
LENGTH_BASE = LENGTH + BLOCKS["base"]
SEQUENCE = LENGTH_BASE + BLOCKS["flanks"]
GEOMETRY = SEQUENCE + BLOCKS["geometry"]
FEATURES = {"length": LENGTH, "length_base": LENGTH_BASE,
            "sequence": SEQUENCE, "geometry": GEOMETRY}


def schema():
    return {
        "version": SCHEMA_VERSION,
        "coordinates": "hg19 0-based half-open",
        "flank_size_each": FLANK_SIZE,
        "feature_sets": FEATURES,
        "categorical": CATEGORICAL,
        "target": "ALT tumor median fraction of retained reads with non-reference length",
    }


def allowed_columns(columns):
    columns = tuple(columns)
    unknown = set(columns).difference(GEOMETRY)
    if unknown:
        raise ValueError(f"Forbidden model columns: {sorted(unknown)}")
    return columns


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def read_design(path):
    raw = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = KEY + ["length", "base", "left_flank", "right_flank", "dist_to_edge", "crosses_edge"]
    missing = set(required).difference(raw.columns)
    if missing:
        raise ValueError(f"Missing design columns: {sorted(missing)}")
    raw = raw[required].copy()
    for column in ["start", "end", "length", "dist_to_edge"]:
        valid = raw[column].str.fullmatch(r"-?[0-9]+")
        if not valid.all():
            raise ValueError(f"Invalid integer {column} at TSV rows {(raw.index[~valid] + 2).tolist()}")
        raw[column] = raw[column].astype("int64")

    valid = (
        raw.chrom.str.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)")
        & raw.amplicon.str.fullmatch(r"[^\s,]+(?:,[^\s,]+)*")
        & raw.start.ge(0)
        & raw.length.gt(0)
        & raw.end.sub(raw.start).eq(raw.length)
        & raw.base.isin(list(BASES))
        & raw.left_flank.str.fullmatch(r"[ACGT]{10}")
        & raw.right_flank.str.fullmatch(r"[ACGT]{10}")
        & raw.left_flank.str[-1].ne(raw.base)
        & raw.right_flank.str[0].ne(raw.base)
        & raw.crosses_edge.isin(["True", "False"])
        & raw.crosses_edge.eq("True").eq(raw.dist_to_edge.lt(0))
        & ~raw.duplicated(SITE, keep=False)
    )
    if not valid.all():
        raise ValueError(f"Malformed or duplicate design loci at TSV rows {(raw.index[~valid] + 2).tolist()}")
    raw["crosses_edge"] = raw.crosses_edge.eq("True")
    raw = raw.rename(columns={"length": "ref_length"})
    return raw.join(flank_features(raw))


def flank_features(raw):
    """Shared reference-context descriptors for validated ten-base flanks."""
    rows = []
    for row in raw.itertuples(index=False):
        counts = Counter(row.left_flank + row.right_flank)
        total = 2 * FLANK_SIZE
        probs = [count / total for count in counts.values()]
        neighboring_runs = [sum(1 for _ in bases)
                            for flank in (row.left_flank, row.right_flank)
                            for _, bases in groupby(flank)]
        rows.append({
            "left_adjacent": row.left_flank[-1],
            "right_adjacent": row.right_flank[0],
            "flank_gc": (counts["G"] + counts["C"]) / total,
            "flank_entropy": -sum(p * math.log2(p) for p in probs),
            "same_base_density": counts[row.base] / total,
            "longest_neighbor_run": max(neighboring_runs),
        })
    return pd.DataFrame(rows, columns=BLOCKS["flanks"], index=raw.index)


def validate_windows(frame):
    """No cross-amplicon overlap, so any grouped split isolates feature windows."""
    for _, part in frame.groupby("chrom"):
        rows = list(part.sort_values("start").itertuples())
        for i, row in enumerate(rows):
            for other in rows[i + 1:]:
                if other.start - FLANK_SIZE >= row.end + FLANK_SIZE:
                    break
                if row.amplicon != other.amplicon:
                    raise ValueError(
                        f"Overlapping feature windows: {row.amplicon} {row.chrom}:{row.start}-{row.end}; "
                        f"{other.amplicon} {other.chrom}:{other.start}-{other.end}"
                    )


def training_features(design_path, fold_path):
    design = read_design(design_path)
    frozen = read_tsv(fold_path)
    if (len(frozen) != 421 or frozen.amplicon.nunique() != 190
            or frozen.duplicated(SITE).any() or not frozen.status.eq("usable").all()
            or not frozen.tumor.between(0, 1).all()):
        raise ValueError("Invalid frozen ALT inventory")
    design = design.rename(columns={"ref_length": "design_length", "base": "design_base"})
    joined = frozen.merge(design, on=KEY, how="left", validate="one_to_one")
    valid = joined.ref_length.eq(joined.design_length) & joined.base.eq(joined.design_base)
    valid &= joined.crosses_edge.eq(False) & ~joined.amplicon.str.contains(",")
    if not valid.all():
        raise ValueError(f"Missing/conflicting usable design loci: {joined.loc[~valid, KEY].to_dict('records')}")
    if set(joined.fold) != set(range(5)) or joined.groupby("amplicon").fold.nunique().ne(1).any():
        raise ValueError("Frozen folds do not isolate all amplicons")
    validate_windows(joined)
    return joined.drop(columns=["design_length", "design_base"])


def median_map(training):
    return training.groupby("ref_length").tumor.median().to_dict()


def baseline_prediction(lengths, medians):
    supported = np.array(sorted(medians))
    lengths = np.asarray(lengths)
    nearest = supported[np.abs(lengths[:, None] - supported).argmin(axis=1)]
    return np.array([medians[length] for length in nearest]), lengths != nearest


def verify_frozen_baseline(frame):
    for fold in sorted(frame.fold.unique()):
        train, test = frame[frame.fold.ne(fold)], frame[frame.fold.eq(fold)]
        predicted, fallback = baseline_prediction(test.ref_length, median_map(train))
        np.testing.assert_allclose(predicted, test.baseline.to_numpy(), atol=5e-11, rtol=0)
        np.testing.assert_array_equal(fallback, test.extrapolated)
    mae = 100 * (frame.tumor - frame.baseline).abs().mean()
    if round(mae, 4) != 1.6313:
        raise ValueError(f"Unexpected frozen length baseline MAE: {mae}")
    return mae
