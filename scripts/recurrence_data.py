"""Load the frozen four-mer cohorts for offline recurrence prediction."""

from pathlib import Path

import numpy as np
import pandas as pd
from pandas.api.types import is_integer_dtype

from hg002_repeats import COUNTS, annotate
from homopolymer_features import BASES, FLANK_SIZE, SEQUENCE, SITE, flank_features

MOTIFS = Path(__file__).resolve().parents[1] / "results/motifs"
RUNS = ("SRR1767406", "SRR1767407", "SRR1767408", "SRR1767409")
CONTEXT = ["base", "left_flank", "right_flank"]
DIRECTIONS = ("forward", "reverse")
PREDICTORS = SEQUENCE + DIRECTIONS


def allowed_predictors(columns):
    columns = tuple(columns)
    unknown = set(columns).difference(PREDICTORS)
    if unknown:
        raise ValueError(f"Forbidden recurrence predictors: {sorted(unknown)}")
    return columns


def _read(directory, name, columns):
    return pd.read_csv(directory / f"{name}.tsv", sep="\t", usecols=columns)


def _validate_keys(frame, extra, source):
    key = SITE + extra
    duplicated = frame.duplicated(key, keep=False)
    if duplicated.any():
        examples = frame.loc[duplicated, key].head().to_dict("records")
        raise ValueError(f"Duplicate {source} identifiers: {examples}")
    if not all(is_integer_dtype(frame[col]) for col in ["start", "end"]):
        raise ValueError(f"Invalid {source} coordinates: start and end must be integers")
    valid = (
        frame.chrom.str.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)", na=False)
        & frame.start.ge(0)
        & frame.end.sub(frame.start).eq(4)
    )
    if not valid.all():
        examples = frame.loc[~valid, key].head().to_dict("records")
        raise ValueError(f"Invalid {source} four-mer identifiers: {examples}")


def _design(frame):
    _validate_keys(frame, [], "design")
    valid = (
        frame.base.isin(list(BASES))
        & frame.left_flank.str.fullmatch(rf"[ACGT]{{{FLANK_SIZE}}}", na=False)
        & frame.right_flank.str.fullmatch(rf"[ACGT]{{{FLANK_SIZE}}}", na=False)
        & frame.left_flank.str[-1].ne(frame.base)
        & frame.right_flank.str[0].ne(frame.base)
    )
    if not valid.all():
        examples = frame.loc[~valid, SITE].head().to_dict("records")
        raise ValueError(f"Invalid four-mer context: {examples}")
    if not all(is_integer_dtype(frame[col]) and frame[col].ge(0).all() for col in DIRECTIONS):
        raise ValueError("Invalid Hi-Q counts: forward and reverse must be nonnegative integers")
    design = frame.assign(ref_length=frame.end - frame.start).join(flank_features(frame))
    return design[SITE + list(allowed_predictors(PREDICTORS))].reset_index(drop=True)


def _events(runs, cohort):
    _validate_keys(runs, ["run"], "HG002 run")
    if set(runs.run) != set(RUNS):
        raise ValueError(f"Expected the four HG002 run identifiers {RUNS}")
    expected = pd.MultiIndex.from_frame(cohort[SITE].merge(
        pd.DataFrame({"run": RUNS}), how="cross"
    ))
    actual = pd.MultiIndex.from_frame(runs[SITE + ["run"]])
    missing, extra = expected.difference(actual), actual.difference(expected)
    if len(missing) or len(extra):
        raise ValueError(f"Invalid HG002 run grid: missing {missing[:5].tolist()}, "
                         f"unexpected {extra[:5].tolist()}")
    if (not all(is_integer_dtype(runs[col]) for col in COUNTS)
            or runs[COUNTS].lt(0).any().any()
            or runs.alt_f.gt(runs.dp_f).any()
            or runs.alt_r.gt(runs.dp_r).any()):
        raise ValueError("Invalid HG002 read counts")

    first = runs.loc[runs.run.eq(RUNS[0])].set_index(SITE)
    archived_first = cohort.set_index(SITE)[COUNTS]
    if not first.loc[archived_first.index, COUNTS].equals(archived_first):
        raise ValueError(f"HG002 {RUNS[0]} read counts differ from the frozen cohort")

    measured = annotate(runs[COUNTS], "")
    valid = runs.qc.eq(measured.qc) & np.isclose(
        runs.instability, measured.instability, rtol=0, atol=1e-12, equal_nan=True
    )
    if not valid.all():
        examples = runs.loc[~valid, SITE + ["run"]].head().to_dict("records")
        raise ValueError(f"Archived HG002 coverage or instability disagrees with read counts: {examples}")

    # Exact threshold comparison in count space, with ineligible measurements left missing.
    event = (10 * (runs.alt_f + runs.alt_r)).ge(runs.dp_f + runs.dp_r)
    return runs.assign(event=event.astype(float).where(measured.qc.eq("eligible"))).pivot(
        index=SITE, columns="run", values="event"
    )[list(RUNS)]


def load_hg(directory=MOTIFS):
    """Return one row per HG002 locus with one nullable event per technical run."""
    cohort = _read(directory, "cohort", SITE + ["base", "ref_length", "window"] + COUNTS)
    _validate_keys(cohort, [], "HG002 cohort")
    if not cohort.ref_length.eq(4).all():
        raise ValueError("HG002 cohort reference lengths must be four")
    archived = _read(directory, "recurrence", SITE + CONTEXT + list(DIRECTIONS)
                     + ["high_runs", "table", "window"])
    _validate_keys(archived, ["table"], "HG002 recurrence")
    if set(archived.table) != {"HiQ", "ProtonI"}:
        raise ValueError("Expected HiQ and ProtonI HG002 recurrence slices")
    hiq = archived.loc[archived.table.eq("HiQ")].set_index(SITE).sort_index()
    proton = archived.loc[archived.table.eq("ProtonI")].set_index(SITE).sort_index()
    identity = CONTEXT + ["window"]
    if not hiq[identity].equals(proton[identity]):
        raise ValueError("Conflicting HG002 recurrence contexts across motif tables")
    if not hiq[["base", "window"]].equals(cohort.set_index(SITE).sort_index()[["base", "window"]]):
        raise ValueError("HG002 recurrence identifiers or context differ from the frozen cohort")

    runs = _read(directory, "runs", SITE + COUNTS + ["run", "qc", "instability"])
    events = _events(runs, cohort).reindex(hiq.index)
    complete = events.notna().all(axis=1)
    high = events.sum(axis=1).where(complete)
    if not high.equals(hiq.high_runs):
        raise ValueError("Rebuilt HG002 high-run counts differ from the archived Hi-Q counts")
    totals = (len(events), int(complete.sum()), int(high.ge(3).sum()))
    if totals != (964, 902, 111):
        raise ValueError(f"Unexpected HG002 locus, complete and recurrent totals: {totals}")
    return _design(hiq.reset_index()).join(events.reset_index(drop=True))


def load_alt(directory=MOTIFS):
    """Project only reference design inputs from the archived ALT Hi-Q scores."""
    raw = _read(directory, "scores", SITE + CONTEXT + list(DIRECTIONS) + ["table"])
    design = _design(raw.loc[raw.table.eq("HiQ")])
    if len(design) != 295:
        raise ValueError(f"Expected 295 ALT Hi-Q four-mers, got {len(design)}")
    return design
