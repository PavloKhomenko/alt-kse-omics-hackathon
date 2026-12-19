"""Evaluate frozen HG002 rankings against complete-case HG003 recurrence."""

import numpy as np
import pandas as pd

from hg002_repeats import COUNTS, KEY, annotate
from recurrence_metrics import STRATEGIES, evaluate

RUNS = ("SRR1767411", "SRR1767414", "SRR1767415", "SRR1767417")
MISSING = "missing_run_measurement"
SCENARIOS = (
    ("hg003_matched", "matched", "hg003_recurrent"),
    ("hg003_eligible", "hg003_complete", "hg003_recurrent"),
    ("hg002_matched", "matched", "hg002_recurrent"),
)


def _audit_runs(loci, runs):
    key = KEY + ["run"]
    runs = runs[key + ["genotype", *COUNTS, "qc", "instability"]].reset_index(drop=True)
    grid = loci[KEY].merge(pd.DataFrame({"run": RUNS}), how="cross")
    if runs.duplicated(key).any():
        raise ValueError("Duplicate HG003 locus/run measurements")
    if not pd.MultiIndex.from_frame(runs[key]).isin(pd.MultiIndex.from_frame(grid[key])).all():
        raise ValueError("Unexpected HG003 locus or run identifier")
    if runs.genotype.isna().any() or runs.genotype.eq("").any():
        raise ValueError("HG003 measurements require a genotype disposition")
    if runs.groupby(KEY)["genotype"].nunique().gt(1).any():
        raise ValueError("HG003 genotype disposition varies across runs at a locus")

    reference = runs.genotype.eq("reference")
    excluded = runs.loc[~reference]
    if excluded[COUNTS + ["instability"]].notna().any().any() or not excluded.qc.eq(excluded.genotype).all():
        raise ValueError("HG003 genotype exclusions must have missing measurements and matching QC")

    measured = runs.loc[reference, COUNTS].astype(float)
    counts = measured.to_numpy()
    if (not np.isfinite(counts).all() or (counts < 0).any() or (counts != np.floor(counts)).any()
            or measured.alt_f.gt(measured.dp_f).any() or measured.alt_r.gt(measured.dp_r).any()):
        raise ValueError("Invalid HG003 read counts")
    annotated = annotate(measured, "")
    if (not runs.loc[reference, "qc"].eq(annotated.qc).all()
            or not np.isclose(runs.loc[reference, "instability"].astype(float), annotated.instability,
                              rtol=0, atol=1e-12, equal_nan=True).all()):
        raise ValueError("HG003 coverage QC or instability disagrees with read counts")

    high = (10 * (measured.alt_f + measured.alt_r)).ge(measured.dp_f + measured.dp_r)
    events = high.astype(float).where(annotated.qc.eq("eligible"))
    audit = grid.merge(runs.assign(event=events), on=key, how="left", validate="one_to_one")
    audit["qc"] = audit.qc.fillna(MISSING)
    return audit


def _coverage(loci, runs):
    audit = runs.merge(loci[KEY + ["hg002_complete"]], on=KEY, validate="many_to_one")
    parts = [("frozen", audit), ("hg002_complete", audit.loc[audit.hg002_complete])]
    return pd.concat([
        part.groupby(["run", "qc"], sort=True).size().rename("n").reset_index().assign(scope=scope)
        for scope, part in parts
    ], ignore_index=True)[["scope", "run", "qc", "n"]]


def _paired(loci, chromosomes):
    matched = loci.loc[loci.matched]
    parts = [("pooled", "all", matched)]
    parts += [("chromosome", chrom, matched.loc[matched.chrom.eq(chrom)]) for chrom in chromosomes]
    rows = []
    for stratum, level, part in parts:
        hg002 = part.hg002_recurrent.eq(1)
        hg003 = part.hg003_recurrent.eq(1)
        n = len(part)
        rows.append(dict(
            stratum=stratum, level=level, n=n,
            both_positive=int((hg002 & hg003).sum()),
            hg002_only=int((hg002 & ~hg003).sum()),
            hg003_only=int((~hg002 & hg003).sum()),
            neither_positive=int((~hg002 & ~hg003).sum()),
            hg002_prevalence=float(hg002.mean()) if n else np.nan,
            hg003_prevalence=float(hg003.mean()) if n else np.nan,
        ))
    return pd.DataFrame(rows)


def _ranking(loci, chromosomes):
    summaries, regions, metrics = [], [], []
    for scenario, eligibility, outcome in SCENARIOS:
        part = loci.loc[loci[eligibility]].assign(positive=lambda frame: frame[outcome])
        summary, regional, detail = evaluate(part)
        regional = regional.set_index("chrom").reindex(chromosomes).rename_axis("chrom").reset_index()
        regional[["n", "positives"]] = regional[["n", "positives"]].fillna(0).astype(int)
        regional["omission_reason"] = np.select(
            [regional.n.eq(0), regional.positives.eq(0)],
            ["no_eligible_loci", "no_positives"], default="",
        )
        regional["combined_vs_motif"] = regional.combined - regional.motif
        summary["combined_vs_motif"] = regional.combined_vs_motif.mean()
        summary["regions"] = len(regional)
        summary["omitted_regions"] = ",".join(regional.loc[regional.delta.isna(), "chrom"])
        summaries.append(dict(scenario=scenario, **summary))
        regions.append(regional.assign(scenario=scenario))
        metrics.append(detail.assign(scenario=scenario))
    return (pd.DataFrame(summaries), pd.concat(regions, ignore_index=True),
            pd.concat(metrics, ignore_index=True))


def _decision(runs, summary, metrics):
    measured_runs = set(runs.loc[runs.dp_f.notna(), "run"])
    missing_runs = [run for run in RUNS if run not in measured_runs]
    primary = summary.set_index("scenario").loc["hg003_matched"]
    pooled = metrics.loc[metrics.scenario.eq("hg003_matched") & metrics.stratum.eq("pooled")]
    hits = pooled.set_index("strategy").hits20
    hit_delta = hits["combined"] - hits["base_rate"]
    if missing_runs or pd.isna(primary.delta) or pd.isna(hit_delta):
        verdict = "insufficient_evidence"
    elif primary.delta > 0 and 2 * primary.wins > primary.paired_regions and hit_delta > 0:
        verdict = "pursue_unrelated_donor"
    else:
        verdict = "investigate_coverage_and_run_noise"
    return pd.DataFrame([dict(
        verdict=verdict, missing_runs=",".join(missing_runs), delta=primary.delta,
        wins=int(primary.wins), paired_regions=int(primary.paired_regions),
        combined_hits20=hits["combined"], base_rate_hits20=hits["base_rate"],
        hits20_delta=hit_delta,
    )])


def evaluate_transfer(scores, runs):
    """Return deterministic audit, outcome, ranking and decision tables for pinned inputs."""
    if scores.duplicated(KEY).any() or scores[KEY].isna().any().any():
        raise ValueError("Frozen scores require unique, nonmissing loci")
    if not scores.complete.dropna().isin([0, 1]).all():
        raise ValueError("Frozen HG002 complete-case outcomes must be binary")
    if not np.isfinite(scores[list(STRATEGIES)].to_numpy(dtype=float)).all():
        raise ValueError("Frozen scores must be finite")
    loci = scores.sort_values(KEY).reset_index(drop=True).rename(columns={"complete": "hg002_recurrent"})
    audit = _audit_runs(loci, runs)
    grouped = audit.groupby(KEY, sort=False)
    counts = grouped.event.agg(hg003_eligible_runs="count", hg003_high_runs="sum").reset_index()
    loci = loci.merge(counts, on=KEY, validate="one_to_one")
    loci["hg002_complete"] = loci.hg002_recurrent.notna()
    loci["hg003_complete"] = loci.hg003_eligible_runs.eq(len(RUNS))
    loci["hg003_recurrent"] = loci.hg003_high_runs.ge(3).astype(float).where(loci.hg003_complete)
    loci["matched"] = loci.hg002_complete & loci.hg003_complete
    reasons = audit.loc[~audit.qc.eq("eligible"), KEY + ["run", "qc"]].copy()
    reasons["exclusion"] = reasons.run + "=" + reasons.qc
    exclusions = reasons.groupby(KEY).exclusion.agg(",".join).rename("hg003_exclusions")
    loci = loci.merge(exclusions, on=KEY, how="left", validate="one_to_one")
    chromosomes = sorted(loci.chrom.unique())
    summary, regions, metrics = _ranking(loci, chromosomes)
    return dict(loci=loci, runs=audit, coverage=_coverage(loci, audit),
                paired=_paired(loci, chromosomes), summary=summary, regions=regions,
                metrics=metrics, decision=_decision(audit, summary, metrics))
