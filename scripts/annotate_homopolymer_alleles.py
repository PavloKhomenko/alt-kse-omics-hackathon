"""Normalize homopolymer indels and query exact gnomAD v2.1.1 genome alleles."""
from itertools import groupby

import numpy as np
import pandas as pd
import pysam

GNOMAD_RELEASE = "gnomAD genomes v2.1.1 (GRCh37)"
GNOMAD_URL = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/"
    "vcf/genomes/gnomad.genomes.r2.1.1.sites.vcf.bgz"
)
VCF_KEY = ["chrom", "pos", "ref", "alt_allele"]
POP_FIELDS = ["population_status", "population_af", "population_ac", "population_an",
              "population_filter", "population_source"]


def normalize_length(reference, chrom, start, end, base, length):
    run = reference.fetch(chrom, start, end).upper()
    if start < 1 or not run or run != base * (end - start) or length == len(run):
        raise ValueError(f"Invalid homopolymer indel at {chrom}:{start}-{end}")
    offset = start - 1
    anchor = reference.fetch(chrom, offset, start).upper()
    ref = anchor + run
    alt = anchor + base * length
    # Trim shared suffixes and extend to the left as needed for an anchor.
    while ref[-1] == alt[-1]:
        if min(len(ref), len(alt)) == 1:
            if offset == 0:
                break
            offset -= 1
            previous = reference.fetch(chrom, offset, offset + 1).upper()
            ref, alt = previous + ref, previous + alt
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        offset += 1
        ref, alt = ref[1:], alt[1:]
    if reference.fetch(chrom, offset, offset + len(ref)).upper() != ref:
        raise ValueError(f"Normalized REF mismatch at {chrom}:{offset + 1}")
    return chrom, offset + 1, ref, alt


def candidate_keys(table, reference_path):
    columns = ["chrom", "start", "end", "base", "length"]
    shortlist = table[table.noise_assessment.eq("signal")][columns].drop_duplicates()
    with pysam.FastaFile(str(reference_path)) as reference:
        keys = [normalize_length(reference, *row) for row in shortlist.itertuples(index=False, name=None)]
    shortlist["pos"], shortlist["ref"], shortlist["alt_allele"] = (
        [key[1] for key in keys], [key[2] for key in keys], [key[3] for key in keys],
    )
    return table.merge(shortlist, on=columns, how="left", validate="many_to_one")


def validate_cache(cache):
    statuses = ["matched", "filtered", "not_found", "unavailable"]
    if not cache.population_source.eq(GNOMAD_RELEASE).all() or not cache.population_status.isin(statuses).all():
        raise ValueError("Unexpected source or status in the gnomAD cache")
    for column in ["population_af", "population_ac", "population_an"]:
        cache[column] = pd.to_numeric(cache[column].replace("", np.nan), errors="raise")
    if not cache.population_af.dropna().between(0, 1).all():
        raise ValueError("Population allele frequency is outside [0, 1]")


def missing_annotation(status):
    return status, np.nan, np.nan, np.nan, None, GNOMAD_RELEASE


def lookup_gnomad(keys, index_path=None, url=GNOMAD_URL):
    """Fetch exact records from the indexed genome VCF by normalized allele."""
    found = {}
    if index_path is None:
        return {key: missing_annotation("unavailable") for key in keys}
    with pysam.TabixFile(url, index=str(index_path)) as resource:
        for chrom, keys_on_chrom in groupby(sorted(keys), key=lambda key: key[0]):
            contig = chrom.removeprefix("chr")
            requested = set(keys_on_chrom)
            if contig not in resource.contigs:
                found.update((key, missing_annotation("unavailable")) for key in requested)
                continue
            # Nearby candidates share a tabix range request.
            blocks = []
            for position in sorted({key[1] for key in requested}):
                if blocks and position - blocks[-1][1] <= 1000:
                    blocks[-1][1] = position
                else:
                    blocks.append([position, position])
            for first, last in blocks:
                for record in resource.fetch(contig, first - 1, last):
                    _, pos, _, ref, alts, _, filters, info = record.split("\t", 8)
                    fields = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
                    for idx, alt in enumerate(alts.split(",")):
                        key = chrom, int(pos), ref, alt
                        if key not in requested:
                            continue
                        af = allele_value(fields, "AF", idx)
                        ac = allele_value(fields, "AC", idx)
                        an = allele_value(fields, "AN", 0)
                        status = "matched" if filters == "PASS" else "filtered"
                        found[key] = status, af, ac, an, filters, GNOMAD_RELEASE
            for key in requested.difference(found):
                found[key] = missing_annotation("not_found")
    return found


def allele_value(fields, name, index):
    values = fields.get(name, "").split(",")
    value = values[index] if index < len(values) else ""
    return float(value) if value not in {"", "."} else np.nan


def annotate(table, cache, index_path):
    candidates = table[VCF_KEY].dropna().drop_duplicates().copy()
    candidates["pos"] = candidates.pos.astype(int)
    keys = set(candidates.itertuples(index=False, name=None))
    cached = {
        row[:4]: row[4:] for row in cache[[*VCF_KEY, *POP_FIELDS]].itertuples(index=False, name=None)
    }
    lookup_keys = {key for key in keys if key not in cached or cached[key][0] == "unavailable"}
    cached.update(lookup_gnomad(lookup_keys, index_path) if lookup_keys else {})
    annotations = pd.DataFrame(
        [(*key, *cached[key]) for key in sorted(keys)], columns=[*VCF_KEY, *POP_FIELDS],
    )
    annotated = table.merge(annotations, on=VCF_KEY, how="left", validate="many_to_one")
    annotated["population_status"] = annotated.population_status.fillna("not_shortlisted")
    return annotated, annotations
