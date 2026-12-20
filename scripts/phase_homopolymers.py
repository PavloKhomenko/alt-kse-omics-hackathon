"""Read-based phasing of homopolymer length variants against heterozygous SNPs
-> results/hp_het_snps.tsv, results/hp_haplotype_counts.tsv, results/hp_haplotype_evidence.tsv

Usage: python scripts/phase_homopolymers.py [--recall] [--gnomad-index work/gnomad.genomes.r2.1.1.sites.vcf.bgz.tbi]

1. SNPs are called jointly over all BAMs in the panel amplicons (bcftools mpileup | call -> work/phasing/snps.vcf.gz,
   reused unless --recall) and high-confidence heterozygous SNPs are selected per sample.
2. For every sample x het SNP x homopolymer within MAX_PAIR_DIST, each read is measured anchor to anchor with
   count_homopolymer_lengths.classify and, if counted, assigned to the haplotype of its base at the SNP.
3. For every observed non-reference length: Fisher (strands pooled) and Cochran-Mantel-Haenszel stratified by strand,
   Benjamini-Hochberg over all testable rows. hap1 = haplotype with the higher alt fraction.
A gnomAD lookup of the selected SNPs is recorded when a tabix index is given; it is never a filter.
"""
import argparse
import re
import subprocess
import time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests

from count_homopolymer_lengths import MIN_MAPQ, FLANK_BP, classify

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'BioHackathon_ALT_2026'
FASTA, PANEL = DATA / 'hg19.fasta', DATA / 'OncoPanel_Hotspot_210_Designed.bed'
BAMS, WORK, RES = ROOT / 'work' / 'bam', ROOT / 'work' / 'phasing', ROOT / 'results'
HOMOPOLYMERS = RES / 'warmup_homopolymers.tsv'
VCF = WORK / 'snps.vcf.gz'

# SNP calling and selection
CALL_MAPQ, CALL_BASEQ, CALL_MAX_DEPTH = 20, 20, 100000
MIN_QUAL = 30
MIN_SNP_DEPTH = 50
MIN_ALLELE_READS = 10
VAF_RANGE = (0.2, 0.8)
MIN_ALLELE_STRAND = 2   # reads per allele on each strand
HP_CONTEXT_BP, HP_CONTEXT_RUN = 3, 4   # no homopolymer (>= 4 identical bases) within 3 bp, REF or ALT sequence
INSERT_MARGIN, PRIMER_BP = 5, 30       # SNP >= 5 bp inside an insert, not in any amplicon's primer zone
# pairing and testing
MAX_PAIR_DIST = 300
MIN_SNP_BASEQ = 20
MIN_HAP_DEPTH = 20
MIN_ALT_READS = 5
FDR_Q = 0.01
MIN_AF_DIFF = 0.10
MIN_STRAND_HAP_DEPTH = 10   # reads per haplotype on a strand to check that strand
MIN_STRAND_AF_DIFF = 0.05   # hap1 - hap2 alt fraction required on every checked strand
PSEUDO = 0.5
WORKERS = 8

HP_KEY = ['chrom', 'start', 'end']
SNP_KEY = ['snp_pos', 'snp_ref', 'snp_alt']
STRANDS = ['+', '-']


# ---------- SNP selection ----------

def near_run(seq, i, bp=HP_CONTEXT_BP, run=HP_CONTEXT_RUN):
    """True if seq has a run of >= `run` identical bases within `bp` bp of position i (run may include i)."""
    for m in re.finditer(r'(A{%d,}|C{%d,}|G{%d,}|T{%d,})' % ((run,) * 4), seq.upper()):
        if m.start() <= i + bp and m.end() - 1 >= i - bp:
            return True
    return False


def primer_status(pos0, amplicons):
    """(inside an insert with margin, inside any primer zone) for a 0-based position; amplicons = [(start, end)]."""
    inside = any(s + INSERT_MARGIN <= pos0 < e - INSERT_MARGIN for s, e in amplicons)
    primer = any(s - PRIMER_BP <= pos0 < s + INSERT_MARGIN or e - INSERT_MARGIN <= pos0 < e + PRIMER_BP
                 for s, e in amplicons)
    return inside, primer


def site_reasons(ref, alts, qual, context_ref, context_alt, inside, primer):
    """Site-level rejection reasons for a variant record."""
    r = []
    if len(alts) != 1 or len(ref) != 1 or len(alts[0]) != 1:
        r.append('not_biallelic_snp')
    if qual is None or qual < MIN_QUAL:
        r.append('low_qual')
    if context_ref or context_alt:
        r.append('homopolymer_context')
    if not inside or primer:
        r.append('primer_or_outside_insert')
    return r


def sample_reasons(ad, adf, adr):
    """Sample-level rejection reasons for a 0/1 genotype with allele depths (REF, ALT)."""
    r = []
    dp = sum(ad)
    if dp < MIN_SNP_DEPTH:
        r.append('low_depth')
    if min(ad) < MIN_ALLELE_READS:
        r.append('weak_allele')
    vaf = ad[1] / dp if dp else 0
    if not VAF_RANGE[0] <= vaf <= VAF_RANGE[1]:
        r.append('vaf_out_of_range')
    if min(*adf, *adr) < MIN_ALLELE_STRAND:
        r.append('allele_on_one_strand')
    return r


def call_snps(bams, recall):
    if VCF.exists() and Path(f'{VCF}.csi').exists() and not recall:
        print(f'reusing {VCF.relative_to(ROOT)} (--recall to redo)')
        return
    WORK.mkdir(parents=True, exist_ok=True)
    bed, bamlist, tmp = WORK / 'panel.bed', WORK / 'bams.txt', WORK / 'snps.tmp.vcf.gz'
    panel = pd.read_csv(PANEL, sep='\t', skiprows=1, header=None, usecols=[0, 1, 2])
    panel.to_csv(bed, sep='\t', header=False, index=False)
    bamlist.write_text(''.join(f'{b}\n' for b in bams))
    # mpileup is single-threaded: split the panel into WORKERS chunks, call them in parallel, then concat + sort
    chunks = np.array_split(np.arange(len(panel)), WORKERS)
    procs, parts = [], []
    t0 = time.time()
    for i, idx in enumerate(chunks):
        cb, part = WORK / f'panel.{i}.bed', WORK / f'snps.part{i}.bcf'
        panel.iloc[idx].to_csv(cb, sep='\t', header=False, index=False)
        cmd = (f"set -o pipefail; bcftools mpileup -Ou -f '{FASTA}' -R '{cb}' -b '{bamlist}' -I "
               f"-q {CALL_MAPQ} -Q {CALL_BASEQ} -d {CALL_MAX_DEPTH} -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP "
               f"| bcftools call -m -v -V indels -Ob -o '{part}'")
        procs.append(subprocess.Popen(['bash', '-c', cmd], stderr=subprocess.DEVNULL))
        parts.append(part)
    if any(p.wait() for p in procs):
        raise SystemExit('bcftools mpileup/call failed')
    cmd = (f"set -o pipefail; bcftools concat -Ou {' '.join(map(str, parts))} | bcftools sort -Oz -o '{tmp}' "
           f"-T '{WORK}/sorttmp' && bcftools index -f '{tmp}'")
    subprocess.run(['bash', '-c', cmd], check=True, stderr=subprocess.DEVNULL)
    for f in [*parts, *WORK.glob('panel.*.bed')]:
        f.unlink()
    Path(f'{tmp}.csi').rename(f'{VCF}.csi')
    tmp.rename(VCF)
    print(f'SNP calling: {time.time() - t0:.0f} s')


def het_snps(groups, hp):
    """All 0/1 sample x SNP calls with selection status and reasons."""
    panel = pd.read_csv(PANEL, sep='\t', skiprows=1, header=None, usecols=[0, 1, 2, 3],
                        names=['chrom', 'start', 'end', 'amplicon'])
    amps = {c: list(zip(d.start, d.end, d.amplicon)) for c, d in panel.groupby('chrom')}
    rows = []
    with pysam.VariantFile(str(VCF)) as vcf, pysam.FastaFile(str(FASTA)) as fa:
        for rec in vcf:
            pos0, ref, alts = rec.pos - 1, rec.ref.upper(), [a.upper() for a in rec.alts or ()]
            ctx = fa.fetch(rec.chrom, pos0 - 10, pos0 + 11).upper()
            snp = len(alts) == 1 and len(ref) == 1 and len(alts[0]) == 1
            c_ref = near_run(ctx, 10)
            c_alt = near_run(ctx[:10] + alts[0] + ctx[11:], 10) if snp else False
            spans = [(s, e) for s, e, _ in amps.get(rec.chrom, [])]
            inside, primer = primer_status(pos0, spans)
            site = site_reasons(ref, alts, rec.qual, c_ref, c_alt, inside, primer)
            amplicon = ','.join(a for s, e, a in amps.get(rec.chrom, []) if s <= pos0 < e) or '.'
            for sm, call in rec.samples.items():
                if call.get('GT') not in [(0, 1), (1, 0)] or not snp:
                    continue
                ad, adf, adr = tuple(call['AD'][:2]), tuple(call['ADF'][:2]), tuple(call['ADR'][:2])
                reasons = site + sample_reasons(ad, adf, adr)
                rows.append(dict(sample=sm, group=groups[sm], chrom=rec.chrom, snp_pos=rec.pos, snp_ref=ref,
                                 snp_alt=alts[0], amplicon=amplicon, qual=round(rec.qual, 1), dp=sum(ad),
                                 ref_reads=ad[0], alt_reads=ad[1], vaf=round(ad[1] / max(sum(ad), 1), 4),
                                 ref_fwd=adf[0], ref_rev=adr[0], alt_fwd=adf[1], alt_rev=adr[1],
                                 status='rejected' if reasons else 'selected', reasons=';'.join(reasons)))
    s = pd.DataFrame(rows)
    # gene from the homopolymer annotation of the same amplicon, where there is one
    genes = hp.drop_duplicates('amplicon').set_index('amplicon').gene
    s.insert(s.columns.get_loc('amplicon') + 1, 'gene', s.amplicon.str.split(',').str[0].map(genes).fillna('.'))
    return s


def add_population(snps, index_path):
    snps['population_status'], snps['population_af'] = 'not_looked_up', np.nan
    if index_path is None:
        return snps
    from annotate_homopolymer_alleles import lookup_gnomad
    sel = snps.status == 'selected'
    keys = set(snps.loc[sel, ['chrom', 'snp_pos', 'snp_ref', 'snp_alt']].itertuples(index=False, name=None))
    found = lookup_gnomad(keys, index_path)
    k = list(snps[['chrom', 'snp_pos', 'snp_ref', 'snp_alt']].itertuples(index=False, name=None))
    snps.loc[sel, 'population_status'] = [found[x][0] for x, s in zip(k, sel) if s]
    snps.loc[sel, 'population_af'] = [found[x][1] for x, s in zip(k, sel) if s]
    return snps


# ---------- haplotype counts ----------

def snp_allele(qmap, seq, quals, pos0):
    """Read base at a 0-based reference position, or None if deleted or below MIN_SNP_BASEQ."""
    qp = qmap.get(pos0)
    if qp is None or (quals is not None and quals[qp] < MIN_SNP_BASEQ):
        return None
    return seq[qp]


def count_sample(args):
    path, snps, hp = args
    counts, unassigned = Counter(), Counter()
    with pysam.AlignmentFile(str(path)) as bam, pysam.FastaFile(str(FASTA)) as fa:
        for h in hp.itertuples():
            near = [s for s in snps if s[0] == h.chrom and
                    max(h.start - s[1], s[1] - (h.end - 1), 0) <= MAX_PAIR_DIST]
            if not near:
                continue
            left = fa.fetch(h.chrom, h.start - FLANK_BP, h.start).upper()
            right = fa.fetch(h.chrom, h.end, h.end + FLANK_BP).upper()
            for r in bam.fetch(h.chrom, h.start - FLANK_BP, h.end + FLANK_BP):
                if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < MIN_MAPQ:
                    continue
                outcome, n = classify(r, h.start, h.end, h.base, left, right)
                if outcome != 'counted':
                    continue
                cover = [s for s in near if r.reference_start <= s[1] < r.reference_end]
                if not cover:
                    continue
                qmap = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
                strand = '-' if r.is_reverse else '+'
                for chrom, pos0, ref, alt in cover:
                    b = snp_allele(qmap, r.query_sequence, r.query_qualities, pos0)
                    if b in (ref, alt):
                        counts[h.chrom, h.start, h.end, pos0 + 1, ref, alt, b, strand, n] += 1
                    else:
                        unassigned[h.chrom, h.start, h.end, pos0 + 1, ref, alt] += 1
    return counts, unassigned


# ---------- evidence ----------

def cmh(tables):
    """CMH p-value and pooled odds ratio over 2x2 strata; strata without reads on both rows (or n < 2) dropped."""
    t = [np.asarray(x, float) for x in tables if min(np.sum(x, axis=1)) > 0 and np.sum(x) >= 2]
    if not t or all(min(np.sum(x, axis=0)) == 0 for x in t):
        return np.nan, np.nan
    st = StratifiedTable([x for x in t])
    with np.errstate(divide='ignore', invalid='ignore'):
        return st.test_null_odds(correction=True).pvalue, st.oddsratio_pooled


def test_pair(per_strand, ref_allele, alt_allele):
    """Rows for one sample x homopolymer x SNP. per_strand[(allele, strand)] = Counter(length -> reads)."""
    ref_len = per_strand['ref_length']
    alleles = [ref_allele, alt_allele]
    depth = {(a, s): sum(per_strand.get((a, s), {}).values()) for a in alleles for s in STRANDS}
    lengths = sorted({n for k, c in per_strand.items() if k != 'ref_length' for n in c} - {ref_len})
    out = []
    for L in lengths:
        alt = {(a, s): per_strand.get((a, s), {}).get(L, 0) for a in alleles for s in STRANDS}
        d = {a: depth[a, '+'] + depth[a, '-'] for a in alleles}
        x = {a: alt[a, '+'] + alt[a, '-'] for a in alleles}
        af = {a: x[a] / d[a] if d[a] else np.nan for a in alleles}
        h1, h2 = (alt_allele, ref_allele) if (af[alt_allele] > af[ref_allele]) else (ref_allele, alt_allele)
        sf = lambda a, s: alt[a, s] / depth[a, s] if depth[a, s] else np.nan
        testable = min(d.values()) >= MIN_HAP_DEPTH and sum(x.values()) >= MIN_ALT_READS
        p_f = p_c = or_c = np.nan
        if testable:
            p_f = fisher_exact([[x[h1], d[h1] - x[h1]], [x[h2], d[h2] - x[h2]]]).pvalue
            p_c, or_c = cmh([[[alt[h1, s], depth[h1, s] - alt[h1, s]], [alt[h2, s], depth[h2, s] - alt[h2, s]]]
                             for s in STRANDS])
        checked = [s for s in STRANDS if min(depth[h1, s], depth[h2, s]) >= MIN_STRAND_HAP_DEPTH]
        shown = [s for s in checked if sf(h1, s) - sf(h2, s) >= MIN_STRAND_AF_DIFF]
        odds = ((x[h1] + PSEUDO) * (d[h2] - x[h2] + PSEUDO)) / ((d[h1] - x[h1] + PSEUDO) * (x[h2] + PSEUDO))
        out.append(dict(alt_length=L, delta=L - ref_len, testable=testable, hap1_allele=h1, hap2_allele=h2,
                        hap1_af=af[h1], hap2_af=af[h2], hap_af_diff=abs(af[h1] - af[h2]), hap_af_max=af[h1],
                        hap_odds_ratio=odds, cmh_odds_ratio=or_c, hap_pvalue=p_c, fisher_pvalue=p_f,
                        hap1_depth=d[h1], hap2_depth=d[h2], hap1_alt=x[h1], hap2_alt=x[h2],
                        hap1_af_fwd=sf(h1, '+'), hap1_af_rev=sf(h1, '-'), hap2_af_fwd=sf(h2, '+'),
                        hap2_af_rev=sf(h2, '-'), hap_strands_checked=len(checked), hap_strands_shown=len(shown)))
    return out


def finish(ev):
    """BH over testable rows (CMH and Fisher separately), status."""
    for p, q in [('hap_pvalue', 'hap_qvalue'), ('fisher_pvalue', 'fisher_qvalue')]:
        ev[q] = np.nan
        m = ev.testable & ev[p].notna()
        if m.any():
            ev.loc[m, q] = multipletests(ev.loc[m, p], method='fdr_bh')[1]
    assoc = ev.testable & (ev.hap_qvalue < FDR_Q) & (ev.hap_af_diff >= MIN_AF_DIFF)
    # Preserve the original CMH/BH family. Lack of strand coverage cannot
    # establish either agreement or disagreement between directions.
    insufficient = ~ev.testable | ev.hap_qvalue.isna() | (assoc & (ev.hap_strands_checked < 2))
    both = ev.hap_strands_shown == 2
    ev['status'] = np.select([insufficient, assoc & both, assoc], ['untestable', 'haplotype_specific', 'haplotype_one_strand'],
                             'not_associated')
    return ev


def evidence(counts, unassigned, hp):
    key = ['sample', 'group', *HP_KEY, *SNP_KEY]
    ref_len = hp.set_index(HP_KEY).ref_length
    rows = []
    for k, d in counts.groupby(key, sort=True):
        ps = defaultdict(Counter)
        for r in d.itertuples():
            ps[r.haplotype, r.strand][r.length] += r.n
        ps['ref_length'] = ref_len[k[2], k[3], k[4]]
        for row in test_pair(ps, k[6], k[7]):
            rows.append({**dict(zip(key, k)), **row})
    ev = finish(pd.DataFrame(rows))
    # pair-level: best SNP per sample x homopolymer = most reads on its smaller haplotype
    pair = (counts.assign(is_ref=counts.haplotype == counts.snp_ref).groupby([*key, 'is_ref']).n.sum()
            .unstack(fill_value=0).reindex(columns=[False, True], fill_value=0).min(axis=1)
            .rename('min_hap_reads').reset_index())
    pair = pair.sort_values(['sample', *HP_KEY, 'min_hap_reads', 'snp_pos'], ascending=[True] * 4 + [False, True])
    pair['best_snp'] = ~pair.duplicated(['sample', *HP_KEY])
    ev = ev.merge(pair[[*key, 'best_snp']], on=key).merge(unassigned, on=key, how='left')
    ev['unassigned_reads'] = ev.unassigned_reads.fillna(0).astype(int)
    return ev


# ---------- self-check ----------

def selfcheck():
    assert near_run('ACGTAAAACGT', 4) and near_run('ACGTCAAAAGT', 4)       # in run / 1 bp away
    assert not near_run('AGTCAGTCAGTCAGT', 7) and not near_run('AGTCAGTCAGGGAGT', 7)   # 3-base run is fine
    assert near_run('AGTCAGTCGGGGAGT', 7) and not near_run('GGGGAGTCAGTCAGT', 9)     # 4-run 1 bp / 6 bp away
    assert primer_status(150, [(100, 220)]) == (True, False)
    assert primer_status(102, [(100, 220)]) == (False, True)
    assert primer_status(150, [(100, 220), (160, 300)]) == (True, True)  # neighbour's primer zone
    assert site_reasons('A', ['G'], 50, False, False, True, False) == []
    assert site_reasons('A', ['G', 'T'], 50, False, False, True, False) == ['not_biallelic_snp']
    assert sample_reasons((60, 50), (30, 25), (30, 25)) == []
    assert 'allele_on_one_strand' in sample_reasons((60, 40), (30, 40), (30, 0))
    assert 'vaf_out_of_range' in sample_reasons((95, 12), (50, 6), (45, 6))

    def pair(hap_counts):  # {(allele, strand): (alt, other)} with ref length 6, alt length 5
        ps = defaultdict(Counter, ref_length=6)
        for k, (a, o) in hap_counts.items():
            ps[k][5], ps[k][6] = a, o
        return finish(pd.DataFrame(test_pair(ps, 'A', 'G')))

    noise = pair({('A', '+'): (13, 237), ('A', '-'): (12, 238), ('G', '+'): (12, 238), ('G', '-'): (13, 237)})
    assert noise.status.iat[0] == 'not_associated', noise
    germ = pair({('A', '+'): (12, 238), ('A', '-'): (13, 237), ('G', '+'): (237, 13), ('G', '-'): (238, 12)})
    g = germ.iloc[0]
    assert g.status == 'haplotype_specific' and g.hap1_allele == 'G' and abs(g.hap1_af - .95) < .01 and abs(g.hap2_af - .05) < .01
    # strand-only: alt is 40% on + and 2% on - for both haplotypes; haplotype G is read mostly on +
    so = pair({('A', '+'): (20, 30), ('A', '-'): (9, 441), ('G', '+'): (180, 270), ('G', '-'): (1, 49)})
    assert so.fisher_pvalue.iat[0] < 1e-10 and so.hap_pvalue.iat[0] > .05 and so.status.iat[0] == 'not_associated', so
    # haplotype difference on the reverse strand only (flow-context artefact): associated, not consistent
    one = pair({('A', '+'): (0, 250), ('A', '-'): (10, 240), ('G', '+'): (0, 250), ('G', '-'): (75, 175)})
    assert one.hap_pvalue.iat[0] < 1e-6 and one.status.iat[0] == 'haplotype_one_strand', one
    partial = pair({('A', '+'): (0, 250), ('G', '+'): (120, 130)})
    assert partial.hap_qvalue.iat[0] < FDR_Q and partial.status.iat[0] == 'untestable'
    sparse = pair({('A', '+'): (0, 250), ('G', '+'): (9, 0), ('A', '-'): (0, 9), ('G', '-'): (250, 0)})
    assert sparse.hap_qvalue.iat[0] < FDR_Q and sparse.status.iat[0] == 'untestable'
    low = pair({('A', '+'): (5, 5), ('A', '-'): (4, 4), ('G', '+'): (200, 50), ('G', '-'): (200, 50)})
    assert low.status.iat[0] == 'untestable'

    hdr = pysam.AlignmentHeader.from_dict({'SQ': [{'SN': 'chrT', 'LN': 100}]})
    r = pysam.AlignedSegment(hdr)
    r.query_name, r.query_sequence, r.reference_id, r.reference_start, r.cigarstring = 'r', 'ACGTACGTAC', 0, 10, '4M2D6M'
    r.query_qualities = pysam.qualitystring_to_array('IIIIII#III')
    qmap = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
    assert snp_allele(qmap, r.query_sequence, r.query_qualities, 11) == 'C'
    assert snp_allele(qmap, r.query_sequence, r.query_qualities, 14) is None   # deleted
    assert snp_allele(qmap, r.query_sequence, r.query_qualities, 18) is None   # base quality 2


def chrom_key(c):
    c = c.removeprefix('chr')
    return int(c) if c.isdigit() else {'X': 23, 'Y': 24}.get(c, 25)


def order(df, before, after):
    return df.assign(_c=df.chrom.map(chrom_key)).sort_values([*before, '_c', *after]).drop(columns='_c')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--recall', action='store_true', help='redo SNP calling even if work/phasing/snps.vcf.gz exists')
    ap.add_argument('--gnomad-index', type=Path, help='local tabix index of the gnomAD v2.1.1 genomes sites VCF')
    args = ap.parse_args()
    selfcheck()
    for p, step in [(FASTA, 'organisers data'), (PANEL, 'organisers data'), (HOMOPOLYMERS, 'warmup_homopolymers.py')]:
        if not p.exists():
            raise SystemExit(f'{p} missing: {step}')
    bams = [b for b in sorted(BAMS.glob('*.bam')) if not b.name.endswith('.tmp.bam')]
    if not bams:
        raise SystemExit(f'no BAMs in {BAMS}: run scripts/align_samples.py first')
    groups = {}
    for b in bams:
        with pysam.AlignmentFile(str(b)) as f:
            rg = f.header.to_dict()['RG'][0]
            groups[rg['SM']] = rg['DS']
    hp = pd.read_csv(HOMOPOLYMERS, sep='\t').rename(columns={'length': 'ref_length'})

    t0 = time.time()
    call_snps(bams, args.recall)
    snps = add_population(het_snps(groups, hp), args.gnomad_index)
    sel = snps[snps.status == 'selected']
    by_sample = {s: [(r.chrom, r.snp_pos - 1, r.snp_ref, r.snp_alt) for r in d.itertuples()] for s, d in sel.groupby('sample')}
    hp_cols = hp[['chrom', 'start', 'end', 'base', 'ref_length']]
    jobs = [(b, by_sample.get(b.stem, []), hp_cols) for b in bams]
    with Pool(min(WORKERS, len(jobs))) as pool:
        out = pool.map(count_sample, jobs)

    key = ['sample', 'group', *HP_KEY, *SNP_KEY]
    counts = pd.DataFrame([(b.stem, groups[b.stem], *k, n) for b, (c, _) in zip(bams, out) for k, n in c.items()],
                          columns=[*key, 'haplotype', 'strand', 'length', 'n'])
    unassigned = pd.DataFrame([(b.stem, groups[b.stem], *k, n) for b, (_, u) in zip(bams, out) for k, n in u.items()],
                              columns=[*key, 'unassigned_reads'])
    counts = counts.merge(hp[[*HP_KEY, 'base', 'ref_length']], on=HP_KEY)
    counts = counts[['sample', 'group', *HP_KEY, 'base', 'ref_length', *SNP_KEY, 'haplotype', 'strand', 'length', 'n']]
    counts = order(counts, ['sample'], ['start', 'snp_pos', 'haplotype', 'strand', 'length'])

    ev = evidence(counts, unassigned, hp)
    ann = hp[[*HP_KEY, 'base', 'ref_length', 'gene', 'amplicon']]
    ev = ev.merge(ann, on=HP_KEY).merge(sel[['sample', 'chrom', *SNP_KEY, 'vaf', 'population_status', 'population_af']]
                                        .rename(columns={'vaf': 'snp_vaf', 'population_status': 'snp_population_status',
                                                         'population_af': 'snp_population_af'}),
                                        on=['sample', 'chrom', *SNP_KEY])
    ev['snp_distance'] = np.maximum.reduce([ev.start - (ev.snp_pos - 1), (ev.snp_pos - 1) - (ev.end - 1),
                                            np.zeros(len(ev), int)])
    cols = ['sample', 'group', *HP_KEY, 'base', 'ref_length', 'gene', 'amplicon', *SNP_KEY, 'snp_distance', 'snp_vaf',
            'snp_population_status', 'snp_population_af', 'best_snp', 'alt_length', 'delta', 'status',
            'hap1_allele', 'hap2_allele', 'hap1_af', 'hap2_af', 'hap_af_diff', 'hap_af_max', 'hap_odds_ratio',
            'cmh_odds_ratio', 'hap_pvalue', 'hap_qvalue', 'fisher_pvalue', 'fisher_qvalue', 'hap1_depth', 'hap2_depth',
            'hap1_alt', 'hap2_alt', 'hap1_af_fwd', 'hap1_af_rev', 'hap2_af_fwd', 'hap2_af_rev', 'hap_strands_checked',
            'hap_strands_shown', 'unassigned_reads']
    ev = order(ev[cols], ['sample'], ['start', 'snp_pos', 'alt_length'])
    snps = order(snps, ['sample'], ['snp_pos'])

    snps.to_csv(RES / 'hp_het_snps.tsv', sep='\t', index=False, float_format='%.4g')
    counts.to_csv(RES / 'hp_haplotype_counts.tsv', sep='\t', index=False)
    ev.to_csv(RES / 'hp_haplotype_evidence.tsv', sep='\t', index=False, float_format='%.4g')

    print(f'{time.time() - t0:.0f} s')
    print(f'het SNP calls: {len(snps)}, selected: {len(sel)} '
          f'({sel[["chrom", "snp_pos"]].drop_duplicates().shape[0]} sites, {sel["sample"].nunique()} samples)')
    print(snps.reasons.str.split(';').explode().replace('', np.nan).value_counts().to_string())
    pairs = ev[[*key]].drop_duplicates()
    print(f'informative SNP-homopolymer pairs: {len(pairs)} in {pairs["sample"].nunique()} samples, '
          f'{pairs[HP_KEY].drop_duplicates().shape[0]} homopolymers')
    print(ev.groupby(['group', 'status']).size().unstack(fill_value=0).to_string())
