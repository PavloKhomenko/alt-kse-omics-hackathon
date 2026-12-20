"""Summarize ALT four-mer deletion phasing and RET genotype strata, without sample IDs."""
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = RES / "strand_by_length"


def ret_genotypes(vcf):
    records = [r for r in vcf.fetch("chr10", 43613842, 43613843)
               if r.pos == 43613843 and r.alleles == ("G", "T")]
    if len(records) != 1:
        raise ValueError("Expected one G/T record at hg19 chr10:43613843")
    labels = {(0, 0): "G/G", (0, 1): "G/T", (1, 0): "G/T", (1, 1): "T/T"}
    return {s: labels.get(c.get("GT"), "unknown") for s, c in records[0].samples.items()}


def ret_summary(counts, genotypes):
    c = counts.query("chrom == 'chr10' and start == 43613771 and end == 43613775").copy()
    c["del1"] = c.n.where(c.length == 3, 0)
    totals = c.groupby(["sample", "group", "strand"])[["del1", "n"]].sum()
    rates = (100 * totals.del1 / totals.n).unstack("strand").reset_index()
    rates["genotype"] = rates["sample"].map(genotypes).fillna("unknown")
    return rates.groupby(["group", "genotype"]).agg(
        samples=("sample", "size"), forward_n=("+", "count"), reverse_n=("-", "count"),
        forward_pct=("+", "median"), reverse_pct=("-", "median")).reset_index()


def ret_paired(evidence):
    r = evidence.query("chrom == 'chr10' and start == 43613771 and delta == -1 "
                       "and snp_pos == 43613843 and snp_ref == 'G' and snp_alt == 'T' "
                       "and hap_strands_checked == 2 and status != 'untestable'").copy()
    if r["sample"].duplicated().any():
        raise ValueError("Duplicate RET pair")
    # hap1 is ordered by pooled fraction, so orient each difference to T minus G.
    sign = r.hap1_allele.eq("T").map({True: 1, False: -1})
    for strand in ("fwd", "rev"):
        r[strand] = 100 * sign * (r[f"hap1_af_{strand}"] - r[f"hap2_af_{strand}"])
    r["positive"] = r.rev > 0
    r["one"] = r.status == "haplotype_one_strand"
    return r.groupby("group").agg(samples=("sample", "size"), reverse_positive=("positive", "sum"),
                                  median_fwd_pp=("fwd", "median"), median_rev_pp=("rev", "median"),
                                  one_strand=("one", "sum")).reset_index()


def screen(hits, evidence):
    # Count each sample once per locus, even if several SNPs are informative.
    rows = []
    for group in ["tumor", "blood"]:
        ev = evidence.loc[(evidence.group == group) & (evidence.delta == -1)]
        for hit in hits.itertuples():
            sub = ev.loc[(ev.chrom == hit.chrom) & (ev.start == hit.start) & (ev.end == hit.end)]
            valid = sub.loc[sub.status != "untestable"]
            rows.append(dict(chrom=hit.chrom, start=hit.start, end=hit.end, gene=hit.gene,
                             group=group, observed=sub["sample"].nunique(),
                             testable=valid["sample"].nunique(),
                             both_checked=valid.loc[valid.hap_strands_checked == 2, "sample"].nunique(),
                             one_strand=valid.loc[valid.status == "haplotype_one_strand", "sample"].nunique(),
                             specific=valid.loc[valid.status == "haplotype_specific", "sample"].nunique()))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    with pysam.VariantFile(str(ROOT / "work/phasing/snps.vcf.gz")) as vcf:
        gt = ret_genotypes(vcf)
    ret = ret_summary(pd.read_csv(RES / "hp_length_counts.tsv", sep="\t"), gt)
    hits = pd.read_csv(OUT / "four_mer_hits.tsv", sep="\t")
    evidence = pd.read_csv(RES / "hp_haplotype_evidence.tsv", sep="\t")
    for name, frame in [("ret_genotypes", ret), ("ret_paired", ret_paired(evidence)),
                        ("four_mer_phasing", screen(hits, evidence))]:
        frame.to_csv(OUT / f"{name}.tsv", sep="\t", index=False, float_format="%.4f")
        print(frame.to_string(index=False))
