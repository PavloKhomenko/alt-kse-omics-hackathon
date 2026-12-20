"""Assess PRJEB20222 same-read phasing for the nine fixed ALT four-mers."""

import argparse
import csv
from collections import Counter, defaultdict
from statistics import median

import pysam

from count_homopolymer_lengths import FASTA, FLANK_BP, MIN_MAPQ, ROOT, classify
from prjeb_input import WORK, selected
from phase_homopolymers import (
    MAX_PAIR_DIST, MIN_ALLELE_READS, MIN_SNP_BASEQ, MIN_SNP_DEPTH, MIN_STRAND_HAP_DEPTH,
    near_run, sample_reasons,
)

RESULTS = ROOT / "results" / "prjeb20222"
BAMS = ROOT / "work" / "prjeb20222" / "bam"
HITS = ROOT / "results" / "strand_by_length" / "four_mer_hits.tsv"
RET = ("chr10", 43613771, 43613775)
RET_POS = 43613842  # rs1800861, 0-based
STRANDS = ("forward", "reverse")
BASES = "ACGT"
COVERAGE_DEPTH = 25


def read_tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, rows, columns):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect_reads(bam, key, base, left, right, lo, hi):
    """Return ALT repeat depths and aggregate SNP observations by position."""
    chrom, start, end = key
    counted = Counter()
    markers = defaultdict(Counter)
    # SNPs in the repeat or its required exact-match flanks would bias assignment.
    flank_start, flank_end = start - FLANK_BP, end + FLANK_BP
    for read in bam.fetch(chrom, flank_start, flank_end):
        if (read.is_unmapped or read.is_secondary or read.is_supplementary
                or read.mapping_quality < MIN_MAPQ or read.query_sequence is None):
            continue
        state, length = classify(read, start, end, base, left, right)
        if state != "counted":
            continue
        strand = "reverse" if read.is_reverse else "forward"
        counted[strand] += 1
        seq, quals = read.query_sequence, read.query_qualities
        if quals is None:
            continue
        deleted = length == end - start - 1
        for query, pos in read.get_aligned_pairs(matches_only=True):
            if lo <= pos < hi and not flank_start <= pos < flank_end:
                allele = seq[query]
                if quals[query] >= MIN_SNP_BASEQ and allele in BASES:
                    markers[pos][strand, allele, deleted] += 1
    return counted, markers


def marker_row(counts, ref, alt):
    """Evaluate a biallelic marker using only jointly usable repeat/SNP reads."""
    row = {}
    for strand in STRANDS:
        for label, allele in (("ref", ref), ("alt", alt)):
            deleted = counts[strand, allele, True]
            row[f"{strand}_{label}_n"] = deleted + counts[strand, allele, False]
            row[f"{strand}_{label}_del"] = deleted

    ref_depth = tuple(row[f"{strand}_ref_n"] for strand in STRANDS)
    alt_depth = tuple(row[f"{strand}_alt_n"] for strand in STRANDS)
    strand_depth = Counter()
    for (strand, _, _), n in counts.items():
        strand_depth[strand] += n
    depth = sum(strand_depth.values())
    other = depth - sum(ref_depth) - sum(alt_depth)
    reasons = (sample_reasons(
        (sum(ref_depth), sum(alt_depth)),
        (ref_depth[0], alt_depth[0]),
        (ref_depth[1], alt_depth[1]),
    ) if depth else ["no_shared_reads"])
    if other >= MIN_ALLELE_READS or (depth and other / depth > 0.05):
        reasons.append("other_base_support")
    row.update(shared_snp_n=depth, other_base_n=other)
    for strand in STRANDS:
        row[f"{strand}_shared_snp_n"] = strand_depth[strand]
        d_ref, d_alt = row[f"{strand}_ref_n"], row[f"{strand}_alt_n"]
        status = (
            ",".join(reasons) if reasons else
            "low_allele_strand_depth" if min(d_ref, d_alt) < MIN_STRAND_HAP_DEPTH else
            "available"
        )
        row[f"{strand}_status"] = status
        if status == "available":
            f_ref = 100 * row[f"{strand}_ref_del"] / d_ref
            f_alt = 100 * row[f"{strand}_alt_del"] / d_alt
            row[f"{strand}_ref_pct"] = round(f_ref, 6)
            row[f"{strand}_alt_pct"] = round(f_alt, 6)
            row[f"{strand}_alt_minus_ref_pp"] = round(f_alt - f_ref, 6)
        else:
            row[f"{strand}_ref_pct"] = None
            row[f"{strand}_alt_pct"] = None
            row[f"{strand}_alt_minus_ref_pp"] = None
    row["both_strands_available"] = int(all(row[f"{s}_status"] == "available" for s in STRANDS))
    return row


def exploratory_markers(counts, seq, lo):
    for pos, observations in sorted(counts.items()):
        ref = seq[pos - lo]
        if sum(observations.values()) < MIN_SNP_DEPTH or ref not in BASES:
            continue
        totals = Counter()
        for (_, base, _), n in observations.items():
            totals[base] += n
        if totals[ref] < MIN_ALLELE_READS:
            continue
        alternatives = [base for base in BASES if base != ref and totals[base] >= MIN_ALLELE_READS]
        if len(alternatives) != 1:
            continue
        alt, = alternatives
        i = pos - lo
        ctx_start, ctx_end = max(0, i - 10), min(len(seq), i + 11)
        ctx, j = seq[ctx_start:ctx_end], i - ctx_start
        if near_run(ctx, j) or near_run(ctx[:j] + alt + ctx[j + 1:], j):
            continue
        yield pos, ref, alt, marker_row(observations, ref, alt)


MARKER_COLUMNS = (
    "run_accession", "sample_accession", "pilot", "chrom", "start", "end", "gene",
    "marker_pos1", "marker_id", "ref", "alt", "repeat_forward_n", "repeat_reverse_n",
    "shared_snp_n", "other_base_n",
    *(f"{strand}_{k}" for strand in STRANDS for k in
      ("shared_snp_n", "ref_n", "ref_del", "alt_n", "alt_del", "status",
       "ref_pct", "alt_pct", "alt_minus_ref_pp")),
    "both_strands_available",
)
SITE_COLUMNS = (
    "chrom", "start", "end", "gene", "samples", "samples_any_counted",
    "samples_covered_both", "samples_exploratory_candidate", "samples_exploratory_phaseable",
    "samples_any_marker_phaseable",
)


def analyze(samples, hits, fasta_path=FASTA, bam_dir=BAMS):
    sites, marker_rows, ret_rows = [], [], []
    intervals = {(hit["chrom"], int(hit["start"]), int(hit["end"])): hit for hit in hits}
    if len(intervals) != 9 or RET not in intervals or any(end - start != 4 for _, start, end in intervals):
        raise ValueError("Expected nine distinct ALT four-mers including RET")
    site_stats = defaultdict(Counter)
    with pysam.FastaFile(str(fasta_path)) as fa:
        context = {}
        for key, hit in intervals.items():
            chrom, start, end = key
            lo, hi = max(0, start - MAX_PAIR_DIST), min(fa.get_reference_length(chrom), end + MAX_PAIR_DIST)
            seq = fa.fetch(chrom, lo, hi).upper()
            if seq[start - lo:end - lo] != hit["base"] * (end - start):
                raise ValueError(f"FASTA does not match ALT repeat {key}")
            context[key] = lo, hi, seq
        ret_lo, _, ret_seq = context[RET]
        if ret_seq[RET_POS - ret_lo] != "G":
            raise ValueError("FASTA does not match rs1800861 hg19 G reference")

        for sample in samples:
            path = bam_dir / f'{sample["run_accession"]}.bam'
            with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
                for key, hit in intervals.items():
                    chrom, start, end = key
                    lo, hi, seq = context[key]
                    i, j = start - lo, end - lo
                    depths, markers = collect_reads(bam, key, hit["base"],
                                                    seq[i - FLANK_BP:i], seq[j:j + FLANK_BP], lo, hi)
                    info = {
                        "run_accession": sample["run_accession"],
                        "sample_accession": sample["sample_accession"],
                        "pilot": sample["pilot"],
                        "chrom": chrom, "start": start, "end": end, "gene": hit["gene"],
                        "repeat_forward_n": depths["forward"], "repeat_reverse_n": depths["reverse"],
                    }
                    exploration = []
                    for pos, ref, alt, values in exploratory_markers(markers, seq, lo):
                        if key != RET or pos != RET_POS:
                            exploration.append(dict(info, marker_pos1=pos + 1, marker_id="exploratory",
                                                    ref=ref, alt=alt, **values))
                    marker_rows.extend(exploration)
                    fixed_phaseable = False
                    if key == RET:
                        fixed = marker_row(markers.get(RET_POS, Counter()), "G", "T")
                        ret_rows.append(dict(info, raw_repeat=bam.count(chrom, start, end),
                                             raw_marker=bam.count(chrom, RET_POS, RET_POS + 1),
                                             marker_pos1=RET_POS + 1, marker_id="rs1800861",
                                             ref="G", alt="T", **fixed))
                        fixed_phaseable = bool(fixed["both_strands_available"])
                    exploratory_phaseable = any(row["both_strands_available"] for row in exploration)
                    site_stats[key].update({
                        "samples_any_counted": bool(sum(depths.values())),
                        "samples_covered_both": all(depths[s] >= COVERAGE_DEPTH for s in STRANDS),
                        "samples_exploratory_candidate": bool(exploration),
                        "samples_exploratory_phaseable": exploratory_phaseable,
                        "samples_any_marker_phaseable": fixed_phaseable or exploratory_phaseable,
                    })

    for key, hit in intervals.items():
        chrom, start, end = key
        sites.append(dict(chrom=chrom, start=start, end=end, gene=hit["gene"],
                          samples=len(samples), **site_stats[key]))
    return sites, marker_rows, ret_rows


def paired_summary(rows):
    """Compare both directions on the same set of informative runs."""
    groups = defaultdict(list)
    keys = ("chrom", "start", "gene", "marker_pos1", "ref", "alt")
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    for key, group in sorted(groups.items()):
        paired = [r for r in group if r["both_strands_available"]]
        if not paired and key[3] != RET_POS + 1:
            continue
        result = dict(zip(keys, key), paired_n=len(paired))
        for strand in STRANDS:
            effects = [r[f"{strand}_alt_minus_ref_pp"] for r in paired]
            result[strand + "_median_pp"] = median(effects) if effects else None
            result[strand + "_positive"] = sum(v > 0 for v in effects) if effects else None
        yield result


def make_report(mode, sites, marker_rows, ret_rows):
    n = len(ret_rows)
    pilot_n = sum(row["pilot"] == "1" for row in ret_rows)
    covered_both = sum(row["both_strands_available"] for row in ret_rows)
    candidates = {(r["chrom"], r["start"], r["marker_pos1"], r["ref"], r["alt"]) for r in marker_rows}
    phaseable = {r["sample_accession"] for r in marker_rows if r["both_strands_available"]}
    shared = sum(r["shared_snp_n"] > 0 for r in ret_rows)
    shared_covered = sum(all(r[f"{s}_shared_snp_n"] >= COVERAGE_DEPTH for s in STRANDS) for r in ret_rows)
    lines = [
        "# Фазування чотирибазових повторів у PRJEB20222",
        "",
        f"{'Повна серія' if mode == 'full' else 'Пілотна серія'} охоплює {n} зразків, із них {pilot_n} пілотних. "
        "Координати повторів наведено для hg19 як напіввідкриті інтервали від нуля. "
        "Координати SNP у TSV відраховуються від одиниці.",
        "",
        "## Доступність за локусом",
        "",
        "| Ген і початок повтору | Будь-яка глибина | ≥25 прочитань у кожному напрямку | "
        "Додатковий кандидат | Додатковий маркер фазується | Будь-який маркер фазується |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in sites:
        metrics = [f'{row[k]}/{row["samples"]}' for k in SITE_COLUMNS[5:]]
        lines.append(f'| {row["gene"]} {row["chrom"]}:{row["start"]} | ' + " | ".join(metrics) + " |")
    lines.extend([
        "",
        f"Після попереднього відбору отримано {len(candidates)} унікальних пар позиції-кандидата й повтору. "
        f"Із {len(marker_rows)} спостережень цих пар у зразках "
        f"{sum('vaf_out_of_range' in r['forward_status'] for r in marker_rows)} "
        "мають частку альтернативного алеля поза межами 20–80%. "
        f"Кількість зразків із придатним додатковим маркером в обох напрямках становить {len(phaseable)}/{n}.",
        "",
        "## Парне порівняння RET rs1800861",
        "",
        f"До фільтрації принаймні одне вирівнювання перекриває повтор у "
        f"{sum(r['raw_repeat'] > 0 for r in ret_rows)}/{n} зразків, а позицію SNP у "
        f"{sum(r['raw_marker'] > 0 for r in ret_rows)}/{n}.",
        f"Медіана числа вирівнювань на позиції SNP становить {median(r['raw_marker'] for r in ret_rows):g}. "
        f"На самому повторі максимум на зразок становить {max(r['raw_repeat'] for r in ret_rows)}.",
        "",
        f"Спільні прочитання з придатною основою SNP є у {shared}/{n} зразків. "
        f"Глибина ≥{COVERAGE_DEPTH} спільних прочитань у кожному напрямку є у {shared_covered}/{n}. "
        f"Парне порівняння у двох напрямках доступне у {covered_both}/{n} зразків.",
        "",
        "| Напрямок | Доступні зразки | Медіана G, % | Медіана T, % | Медіана парної T − G, в.п. | T − G > 0 |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    for strand, label in zip(STRANDS, ("Прямий", "Зворотний")):
        usable = [r for r in ret_rows if r[f"{strand}_status"] == "available"]
        if usable:
            g, t, diff = (median(r[f"{strand}_{k}"] for r in usable)
                          for k in ("ref_pct", "alt_pct", "alt_minus_ref_pp"))
            positive = sum(r[f"{strand}_alt_minus_ref_pp"] > 0 for r in usable)
            vals = f"{g:.2f} | {t:.2f} | {diff:+.2f} | {positive}/{len(usable)}"
        else:
            vals = "недоступно | недоступно | недоступно | недоступно"
        lines.append(f"| {label} | {len(usable)}/{n} | {vals} |")
    lines.extend([
        "",
        "## Критерії та обмеження",
        "",
        f"Для повтору застосовано фільтри ALT. Використано первинні вирівнювання з MAPQ ≥{MIN_MAPQ}, "
        "без кліпінгу біля повтору, з трьома точними, послідовно вирівняними основами на кожному фланзі "
        "та чистою послідовністю повторюваної основи між якорями. "
        f"Потрібна вирівняна основа SNP з BQ ≥{MIN_SNP_BASEQ} в тому самому прочитанні.",
        "",
        f"Додаткові двоалельні кандидати шукали на відстані ≤{MAX_PAIR_DIST} нуклеотидів "
        "від повтору, за межами обов’язкових флангів. Виключено маркери поряд "
        "з гомополімером довжини ≥4 у межах трьох основ у референсному або альтернативному контексті. "
        "Для кандидата потрібні ≥50 спільних прочитань і ≥10 прочитань кожного з двох алелів. "
        "Для парного порівняння потрібні ≥50 прочитань двох алелів. "
        "Частка альтернативного алеля серед них має бути 20–80%, "
        "і кожен алель має бути представлений щонайменше двічі в кожному напрямку. "
        "Інші основи в сукупності можуть давати менше 10 прочитань і не більше 5% глибини SNP. "
        f"У напрямку, де оцінюють ефект, потрібно ≥{MIN_STRAND_HAP_DEPTH} прочитань кожного алеля.",
        "",
        "Для відомого RET rs1800861 (chr10:43613843 G>T) маркер фіксований, "
        "для нього застосовано ті самі пороги глибини, балансу й двоалельності. "
        "Частку делеції визначено як кількість прочитань із довжиною повтору 3, поділену "
        "на кількість усіх придатних прочитань відповідного алеля в цьому напрямку. "
        "Різниці T − G обчислено в кожному зразку окремо. Порожні ефекти в TSV означають "
        "недоступне порівняння й не входять до медіан.",
        "",
        "Додаткові маркери мають розвідувальний статус. Генотипи не імпутовано. "
        "Залежність між зразками невідома. Праймери зовнішньої панелі й ампліконні межі "
        "для цих маркерів не підтверджено. FFPE та відмінності протоколів можуть впливати "
        "на глибину й виміряні частки.",
        "",
        f"[Доступність за локусом](phasing_sites_{mode}.tsv) · "
        f"[Порівняння на спільній множині придатних зразків для обох напрямків](paired_{mode}.tsv)",
        "",
    ])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "full"))
    mode = parser.parse_args().mode
    samples = selected(mode)
    if not samples or len({r["sample_accession"] for r in samples}) != len(samples):
        parser.error(f"{mode} needs at least one run and exactly one run per sample")
    sites, markers, ret = analyze(samples, read_tsv(HITS))
    write_tsv(RESULTS / f"phasing_sites_{mode}.tsv", sites, SITE_COLUMNS)
    write_tsv(WORK / f"phasing_markers_{mode}.tsv", markers, MARKER_COLUMNS)
    write_tsv(WORK / f"ret_paired_{mode}.tsv", ret, (*MARKER_COLUMNS, "raw_repeat", "raw_marker"))
    summary = list(paired_summary(ret + markers))
    write_tsv(RESULTS / f"paired_{mode}.tsv", summary, list(summary[0]))
    (RESULTS / "phasing.md").write_text(make_report(mode, sites, markers, ret), encoding="utf-8")


if __name__ == "__main__":
    main()
