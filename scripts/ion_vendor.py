"""Replay the Torrent Suite motif lookup on the archived ALT four-mers."""

import re
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from homopolymer_metrics import top_weights
from ion_motifs import TABLES
from unexpected_instability import summarize

ROOT = Path(__file__).resolve().parents[1]
SITE = ["chrom", "start", "end"]
MOTIF = re.compile(r"([ACGT.]*)([ACGT])([1-9][0-9]*)([ACGT.]*)")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def parse_motifs(lines):
    groups = defaultdict(list)
    for number, line in enumerate(lines, 1):
        if not line.strip() or line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        match = MOTIF.fullmatch(columns[0])
        if len(columns) < 3 or match is None:
            raise ValueError(f"Malformed motif row {number}")
        left, base, length, right = match.groups()
        length = int(length)
        if length > 20:
            continue
        left, right = left.lstrip("."), right.rstrip(".")
        if len(left) + len(right) > 14:
            raise ValueError(f"Motif row {number} exceeds the collision-free hash length")
        # TMetaData casts the two parsed counts to unsigned short.
        a, b = (int(value) & 0xFFFF for value in columns[1:3])
        probability = a / (a + b) if a + b else -1.0
        groups[base, length].append((len(left), len(right), re.compile(left + "A" + right), probability))
    return groups


def score(groups, context, position):
    if not 0 <= position < len(context):
        return 0.0
    if re.fullmatch(r"[ACGT]+", context) is None:
        raise ValueError("Expected an uppercase A/C/G/T reference context")
    base = context[position]
    start, end = position, position + 1
    while start > 0 and context[start - 1] == base:
        start -= 1
    while end < len(context) and context[end] == base:
        end += 1
    patterns = groups.get((base, end - start))
    if not patterns:
        return 0.0
    max_left = min(start, max(pattern[0] for pattern in patterns))
    max_right = min(len(context) - end, max(pattern[1] for pattern in patterns))
    # The vendor hash encodes the separator as A, so different splits can share a key.
    candidates = defaultdict(set)
    for left in range(max_left + 1):
        for right in range(max_right + 1):
            key = context[start-left:start] + "A" + context[end:end+right]
            candidates[left + right].add(key)
    probabilities = {}
    for left, right, pattern, probability in patterns:
        for key in candidates.get(left + right, ()):
            if pattern.fullmatch(key):
                probabilities[key] = min(probabilities.get(key, probability), probability)
    return float(np.float32(max(0.0, max(probabilities.values(), default=0.0))))


def score_strands(groups, left, base, length, right):
    context = left + base * length + right
    pos = len(left)
    return (score(groups, context, pos),
            score(groups, context.translate(COMPLEMENT)[::-1], len(context) - 1 - pos))


def direction(frame, forward, reverse, rule):
    f, r = frame[forward], frame[reverse]
    if rule == "one_strand_hit":
        return np.select([f.gt(0) & r.eq(0), r.gt(0) & f.eq(0)],
                         ["forward", "reverse"], default="ambiguous")
    return np.select([f.gt(r), r.gt(f)], ["forward", "reverse"], default="ambiguous")


def agreement(frame, predicted):
    measured = frame.af_f_median - frame.af_r_median
    return np.select(
        [measured.isna(), predicted == "ambiguous", measured.eq(0),
         (predicted == "forward") == measured.gt(0)],
        ["missing", "ambiguous", "tie", "agree"], default="disagree",
    )


def evaluate(archive, tables):
    loci, metrics, directions = [], [], []
    for table, part in archive.groupby("table", sort=False):
        data = part.copy()
        pairs = [score_strands(tables[table], row.left_flank, row.base, row.ref_length, row.right_flank)
                 for row in data.itertuples(index=False)]
        data[["vendor_forward", "vendor_reverse"]] = pairs
        methods = {"legacy_count": ("forward", "reverse"),
                   "vendor_score": ("vendor_forward", "vendor_reverse")}
        for method, (forward, reverse) in methods.items():
            values = data[[forward, reverse]].max(axis=1)
            data[method] = values
            data[method + "_weight20"] = top_weights(values.to_numpy(), 20)
            metrics.append(dict(table=table, method=method, **summarize(data, values)))
            for rule in ("one_strand_hit", "higher"):
                key = method + "_" + rule
                data[key + "_direction"] = direction(data, forward, reverse, rule)
                data[key + "_agreement"] = agreement(data, data[key + "_direction"])
                for subset, rows in [("all", data), ("below_10", data[~data.positive]),
                                     ("G4", data[data.base.eq("G")])]:
                    for strand in ("forward", "reverse", "ambiguous"):
                        selected = rows.loc[rows[key + "_direction"].eq(strand)]
                        counts = selected[key + "_agreement"].value_counts()
                        counts = {value: counts.get(value, 0) for value in
                                  ("agree", "disagree", "tie", "missing", "ambiguous")}
                        delta = 100 * (selected.af_f_median - selected.af_r_median)
                        directions.append(dict(table=table, method=method, rule=rule, subset=subset,
                                               predicted=strand, n=len(selected), **counts,
                                               median_f_minus_r_pp=delta.median() if delta.notna().any() else np.nan))
        loci.append(data)
    return pd.concat(loci), pd.DataFrame(metrics), pd.DataFrame(directions)


def main():
    columns = SITE + ["gene", "amplicon", "base", "ref_length", "left_flank", "right_flank",
                      "fold", "tumor", "positive", "table", "forward", "reverse",
                      "af_f_median", "af_r_median"]
    archive = pd.read_csv(ROOT / "results/motifs/scores.tsv", sep="\t", usecols=columns)[columns]
    if set(archive.table) != set(TABLES) or archive.duplicated(["table", *SITE]).any():
        raise ValueError("Unexpected ALT motif tables or repeated sites")
    sites = []
    for _, rows in archive.groupby("table"):
        if (len(rows), rows.positive.sum(), rows.base.eq("G").sum()) != (295, 6, 59):
            raise ValueError("Unexpected ALT cohort")
        if not (rows.ref_length.eq(4).all() and rows.positive.equals(rows.tumor.ge(.10))):
            raise ValueError("Unexpected ALT length or outcome")
        sites.append(rows.drop(columns=["table", "forward", "reverse"]).reset_index(drop=True))
    pd.testing.assert_frame_equal(*sites)

    tables = {}
    for table, (filename, expected) in TABLES.items():
        path = ROOT / "work/ml-review/sse" / filename
        raw = path.read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise ValueError(f"Changed vendor table {path}")
        tables[table] = parse_motifs(raw.decode().splitlines())

    out = ROOT / "results/mechanisms"
    out.mkdir(exist_ok=True)
    for name, rows in zip(("vendor_scores", "vendor_metrics", "vendor_strand"), evaluate(archive, tables)):
        rows.to_csv(out / f"{name}.tsv", sep="\t", index=False, float_format="%.12g")


if __name__ == "__main__":
    main()
