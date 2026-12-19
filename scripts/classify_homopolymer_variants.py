"""Classify observed length changes using leave-donor-out strand backgrounds."""
import argparse
import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import betabinom

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
REFERENCE = ROOT / "BioHackathon_ALT_2026/hg19.fasta"
SITE = ["chrom", "start", "end"]
SAMPLE_SITE = ["sample", "group", *SITE]
ALLELE = [*SAMPLE_SITE, "length"]
MIN_DEPTH = 100
MIN_STRAND = 25
MIN_CONTROLS = 8
MIN_ALT = 4
MARGIN = 0.05
NOISE_MARGIN = 0.02
TAIL_LIMIT = 0.01


def read_table(path, required, key):
    if not path.is_file():
        raise ValueError(f"Missing {path}")
    table = pd.read_csv(path, sep="\t", keep_default_na=False)
    if missing := set(required).difference(table):
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    if table[key].isna().any().any() or table[key].eq("").any().any() or table.duplicated(key).any():
        raise ValueError(f"{path} contains empty or duplicate keys: {key}")
    return table


def load_inputs():
    candidates = read_table(
        RESULTS / "hp_sample_alleles.tsv",
        [*ALLELE, "gene", "base", "ref_length", "status", "reasons", "flags", "sample_flags"],
        ALLELE,
    )[["gene", "base", "ref_length", "status", "reasons", "flags", "sample_flags", *ALLELE]]
    depth = read_table(
        RESULTS / "hp_read_filter.tsv", [*SAMPLE_SITE, "strand", "n_counted"], [*SAMPLE_SITE, "strand"],
    )
    counts = read_table(
        RESULTS / "hp_length_counts.tsv", [*ALLELE, "strand", "n"], [*ALLELE, "strand"],
    )
    for table, field in [(depth, "n_counted"), (counts, "n")]:
        if not table.strand.isin(["+", "-"]).all() or not table.group.isin(["tumor", "blood"]).all():
            raise ValueError("Invalid strand or sample group")
        if not pd.api.types.is_integer_dtype(table[field]) or (table[field] < 0).any():
            raise ValueError(f"Expected nonnegative integer {field}")
    totals = counts.groupby([*SAMPLE_SITE, "strand"]).n.sum()
    expected = depth.set_index([*SAMPLE_SITE, "strand"]).n_counted
    if len(totals.index.difference(expected.index)) or not expected.eq(totals.reindex(expected.index, fill_value=0)).all():
        raise ValueError("Read totals disagree with counted depths")
    if (candidates.length.eq(candidates.ref_length) | candidates.length.lt(0)).any():
        raise ValueError("Candidate rows must have an observed non-reference length")
    wide = depth.pivot(index=SAMPLE_SITE, columns="strand", values="n_counted")
    wide = wide.rename(columns={"+": "dp_f", "-": "dp_r"}).reset_index()
    return candidates, wide, counts


def sample_relationships(depth, path, replicate_path=None):
    """Optional verified links, each with tumor, blood and evidence columns.

    Shared verified blood IDs group tumor replicates. In the absence of a
    mapping, sample IDs form independent groups and tumor pairing is unresolved.
    """
    samples = depth[["sample", "group"]].drop_duplicates().set_index("sample").group
    if not samples.index.is_unique:
        raise ValueError("A sample belongs to more than one group")
    pairs = pd.DataFrame(columns=["tumor", "blood", "evidence"])
    if path is not None:
        pairs = read_table(path, list(pairs), ["tumor"])
        if not pairs.tumor.map(samples).eq("tumor").all() or not pairs.blood.map(samples).eq("blood").all():
            raise ValueError("Pair links must refer to known tumor and blood samples")
        if pairs.evidence.astype(str).str.strip().eq("").any():
            raise ValueError("Every accepted pair requires verification evidence")
    pairs = pairs.set_index("tumor")
    donors = pd.Series(samples.index, index=samples.index)
    donors.update(pairs.blood)
    if replicate_path is not None:
        replicates = read_table(replicate_path, ["sample", "replicate_group", "evidence"], ["sample"])
        if not replicates["sample"].isin(samples.index).all() or (
            replicates[["replicate_group", "evidence"]].astype(str).apply(lambda col: col.str.strip().eq("")).any().any()
        ):
            raise ValueError("Replicate groups require known samples and verification evidence")
        for name, members in replicates.groupby("replicate_group"):
            related = donors.loc[members["sample"]].unique()
            related = sorted(set(related).intersection(pairs.blood))
            if len(related) > 1:
                raise ValueError(f"Conflicting matched blood assignments for replicate group {name}")
            donor = related[0] if related else f"replicate:{name}"
            donors.loc[members["sample"]] = donor
            if related:
                donors.loc[donors.eq(related[0])] = donor
    return pairs, donors


def count_grid(candidates, depth, counts, donors):
    lengths = candidates[[*SITE, "length"]].drop_duplicates()
    grid = depth.merge(lengths, on=SITE)
    alt = counts.pivot(index=ALLELE, columns="strand", values="n")
    alt = alt.rename(columns={"+": "alt_f", "-": "alt_r"}).reset_index()
    grid = grid.merge(alt, on=ALLELE, how="left", validate="one_to_one")
    grid[["alt_f", "alt_r"]] = grid[["alt_f", "alt_r"]].fillna(0).astype(int)
    grid["dp"] = grid[["dp_f", "dp_r"]].sum(axis=1, min_count=2)
    grid["donor"] = grid["sample"].map(donors)
    for strand in ["f", "r"]:
        grid[f"af_{strand}"] = grid[f"alt_{strand}"] / grid[f"dp_{strand}"].where(grid[f"dp_{strand}"] > 0)
    return grid


def background_statistics(control_alt, control_depth):
    """Return median, upper quartile and regularized beta-binomial parameters."""
    fractions = control_alt / control_depth
    center = fractions.mean()
    probability = (control_alt.sum() + 0.5) / (control_depth.sum() + 1)
    inverse_depth = np.mean(1 / control_depth)
    variation = fractions.var(ddof=1)
    binomial_variance = center * (1 - center)
    # Subtract read sampling variance before estimating variation between donors.
    denominator = max(binomial_variance * (1 - inverse_depth), 1e-12)
    dispersion = np.clip((variation - binomial_variance * inverse_depth) / denominator, 0.001, 0.95)
    concentration = 1 / dispersion - 1
    return (
        float(np.median(fractions)), float(np.quantile(fractions, 0.75)),
        probability * concentration, (1 - probability) * concentration,
    )


def make_background(grid, candidates):
    predictions = []
    index = [*SITE, "length", "group"]
    requested = candidates.groupby(index, sort=False)["sample"].agg(set).to_dict()
    for key, group in grid.groupby(index, sort=False):
        targets = requested.get(key)
        if not targets:
            continue
        observed = group[group["sample"].isin(targets)]
        result = observed[ALLELE].copy()
        for strand in ["f", "r"]:
            dp, alt = f"dp_{strand}", f"alt_{strand}"
            controls = group[group.dp.ge(MIN_DEPTH) & group[dp].ge(MIN_STRAND)]
            donors = controls.groupby("donor", sort=False)[[alt, dp]].sum()
            control_donors = donors.index.to_numpy()
            control_alt, control_depth = donors.to_numpy().T
            values = []
            assessments = {}
            for donor in observed.donor.unique():
                other = control_donors != donor
                n = int(other.sum())
                if n < MIN_CONTROLS:
                    assessments[donor] = (n, np.nan, np.nan, np.nan, np.nan)
                else:
                    assessments[donor] = (n, *background_statistics(control_alt[other], control_depth[other]))
            for donor in observed.donor:
                values.append(assessments[donor])
            result[[f"controls_{strand}", f"median_{strand}", f"q75_{strand}",
                    f"alpha_{strand}", f"beta_{strand}"]] = values
        predictions.append(result)
    result = pd.concat(predictions, ignore_index=True).merge(
        grid[[*ALLELE, "dp", "dp_f", "dp_r", "alt_f", "alt_r"]], on=ALLELE, validate="one_to_one",
    )
    for strand in ["f", "r"]:
        dp, alt = f"dp_{strand}", f"alt_{strand}"
        alpha, beta = f"alpha_{strand}", f"beta_{strand}"
        eligible = result.dp.ge(MIN_DEPTH) & result[dp].ge(MIN_STRAND) & result[alpha].notna()
        result[f"tail_{strand}"] = np.nan
        result.loc[eligible, f"tail_{strand}"] = betabinom.sf(
            result.loc[eligible, alt] - 1, result.loc[eligible, dp], result.loc[eligible, alpha], result.loc[eligible, beta],
        )
    return result.drop(columns=["dp", "dp_f", "dp_r", "alt_f", "alt_r", "alpha_f", "alpha_r", "beta_f", "beta_r"])


def matched_normal(candidates, grid, pairs):
    result = candidates.merge(pairs.rename(columns={"blood": "matched_blood", "evidence": "pair_evidence"}),
                              left_on="sample", right_index=True, how="left", validate="many_to_one")
    normal = grid[grid.group.eq("blood")][["sample", *SITE, "length", "dp", "dp_f", "dp_r", "alt_f", "alt_r"]]
    fields = ["dp", "dp_f", "dp_r", "alt_f", "alt_r"]
    normal = normal.rename(columns={"sample": "matched_blood", **{key: f"normal_{key}" for key in fields}})
    result = result.merge(normal, on=["matched_blood", *SITE, "length"], how="left", validate="many_to_one")
    measured = result.normal_dp.ge(MIN_DEPTH) & result.normal_dp_f.ge(MIN_STRAND) & result.normal_dp_r.ge(MIN_STRAND)
    alt = result.normal_alt_f + result.normal_alt_r
    supported = (result.normal_alt_f.ge(MIN_ALT) & result.normal_alt_r.ge(MIN_ALT)
                 & result.normal_alt_f.div(result.normal_dp_f).ge(0.20)
                 & result.normal_alt_r.div(result.normal_dp_r).ge(0.20))
    result["normal_status"] = np.select(
        [result.group.eq("blood"), result.matched_blood.isna(), ~measured, alt.eq(0), supported],
        ["not_applicable", "unresolved_pair", "insufficient_coverage", "no_alt_observed", "alt_supported"],
        default="ambiguous_alt",
    )
    return result


def noise_rules(table, margin=MARGIN):
    eligible = table.status.eq("usable") & table.dp.ge(MIN_DEPTH)
    strands = [table[f"dp_{s}"].ge(MIN_STRAND) for s in ["f", "r"]]
    background = table.q75_f.notna() & table.q75_r.notna()
    measurable = eligible & strands[0] & strands[1] & background
    excess = [table[f"af_{s}"] - table[f"q75_{s}"] for s in ["f", "r"]]
    supported = [delta.ge(margin) & table[f"alt_{s}"].ge(MIN_ALT) for delta, s in zip(excess, ["f", "r"])]
    recurrent_bias = (table.median_f - table.median_r).abs().ge(0.20)
    prevalent = table.median_f.ge(0.20) & table.median_r.ge(0.20)
    within = excess[0].le(NOISE_MARGIN) & excess[1].le(NOISE_MARGIN)
    signal = measurable & supported[0] & supported[1]
    noise = measurable & within & ~prevalent
    assessment = np.select([signal, noise], ["signal", "compatible_with_noise"], default="uncertain")
    reason = np.select(
        [~table.status.eq("usable"), ~table.dp.ge(MIN_DEPTH), ~(strands[0] & strands[1]), ~background,
         signal, noise & recurrent_bias, noise, within & prevalent, supported[0] ^ supported[1]],
        ["site_excluded", "low_total_depth", "low_strand_depth", "background_unavailable",
         "two_strand_excess", "recurrent_strand_artifact", "within_local_background",
         "common_high_fraction_allele", "one_strand_excess"],
        default="insufficient_excess",
    )
    return assessment, reason


def origin_rules(table):
    signal = table.noise_assessment.eq("signal")
    tumor = table.group.eq("tumor")
    population = table.population_status.eq("matched") & table.population_af.ge(0.01)
    balanced = table.af_f.between(0.30, 0.70) & table.af_r.between(0.30, 0.70)
    matched_alt = tumor & table.normal_status.eq("alt_supported")
    matched_zero = tumor & table.normal_status.eq("no_alt_observed")
    low_fraction = table.af.between(0.08, 0.30) & (table.af_f - table.af_r).abs().le(0.20)
    likely_germline = signal & (matched_alt | (balanced & (~tumor | population) & ~matched_zero))
    somatic = signal & tumor & ~population & (
        matched_zero | (table.normal_status.eq("unresolved_pair") & low_fraction))
    labels = np.select(
        [table.noise_assessment.eq("compatible_with_noise"), likely_germline, somatic],
        ["noise", "likely_germline", "somatic_candidate"], default="uncertain",
    )
    reasons = np.select(
        [~signal, likely_germline & matched_alt, likely_germline & ~tumor, likely_germline,
         somatic & matched_zero, somatic, matched_zero & population, table.normal_status.eq("insufficient_coverage")],
        ["origin_not_assessed", "verified_normal_support", "blood_heterozygous_fraction",
         "population_support_and_heterozygous_fraction", "verified_normal_zero_alt",
         "tumor_low_fraction_without_verified_pair", "conflicting_population_and_normal_evidence",
         "matched_normal_undercovered"],
        default="origin_unresolved",
    )
    return labels, reasons


def write_table(table, path):
    """Replace only after a complete TSV has been written."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
        temporary_path = Path(temporary.name)
    try:
        table.to_csv(temporary_path, sep="\t", index=False, float_format="%.8g", lineterminator="\n")
        os.replace(temporary_path, path)
    finally:
        temporary_path.unlink(missing_ok=True)


def main():
    from annotate_homopolymer_alleles import POP_FIELDS, VCF_KEY, annotate, candidate_keys, validate_cache

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, help="Optional verified tumor/blood/evidence TSV")
    parser.add_argument("--replicates", type=Path, help="Optional verified sample/replicate_group/evidence TSV")
    parser.add_argument("--gnomad-index", type=Path, help="Optional local index for the public gnomAD genome VCF")
    parser.add_argument("--population-cache", type=Path, default=RESULTS / "hp_population_annotations.tsv")
    parser.add_argument("--output", type=Path, default=RESULTS / "hp_variant_classification.tsv")
    args = parser.parse_args()

    candidates, depth, counts = load_inputs()
    pairs, donors = sample_relationships(depth, args.pairs, args.replicates)
    grid = count_grid(candidates, depth, counts, donors)
    candidates = candidates.merge(grid.drop(columns="donor"), on=ALLELE, how="left", validate="one_to_one")
    if len(candidates) == 0 or candidates[["alt_f", "alt_r"]].isna().any().any():
        raise ValueError("Candidate alleles must have corresponding read counts")
    candidates["alt"] = candidates.alt_f + candidates.alt_r
    if candidates.alt.le(0).any():
        raise ValueError("Candidate alleles must be observed in the length counts")
    candidates["af"] = candidates.alt / candidates.dp.where(candidates.dp.gt(0))
    background = make_background(grid, candidates)
    candidates = candidates.merge(background, on=ALLELE, validate="one_to_one", how="left")
    candidates = matched_normal(candidates, grid, pairs)
    candidates["noise_assessment"], candidates["noise_reason"] = noise_rules(candidates)
    paired_tails = candidates.tail_f.notna() & candidates.tail_r.notna() & candidates.status.eq("usable")
    candidates["model_assessment"] = np.select(
        [~paired_tails, candidates.tail_f.lt(TAIL_LIMIT) & candidates.tail_r.lt(TAIL_LIMIT)],
        ["unavailable", "two_strand_excess"], default="no_two_strand_excess",
    )
    candidates = candidate_keys(candidates, REFERENCE)
    cache = pd.DataFrame(columns=[*VCF_KEY, *POP_FIELDS])
    if args.population_cache.is_file():
        cache = read_table(args.population_cache, [*VCF_KEY, *POP_FIELDS], VCF_KEY)
        validate_cache(cache)
    candidates, annotations = annotate(candidates, cache, args.gnomad_index)
    candidates["label"], candidates["origin_reason"] = origin_rules(candidates)
    candidates["pos"] = candidates.pos.astype("Int64")
    candidates = candidates.sort_values(ALLELE).reset_index(drop=True)
    write_table(annotations, args.population_cache)
    write_table(candidates, args.output)
    print(candidates.label.value_counts().sort_index().to_string())


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        raise SystemExit(str(error)) from error
