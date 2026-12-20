"""Offline same-read comparison on GIAB. No change to the frozen calling rules."""
from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import pysam

import c_orientation_counts as counts
import giab_pilot as pilot
import hg003
from hg003_qc import BED_NAME

OUT = pilot.ROOT / 'results/giab_neighbors'
TILE = 16384


def catalog(sites, donor, fa):
    """Screen neighbors and extra positives across the 16 KiB tiles with frozen targets."""
    bed, vcf = ((pilot.CACHE / 'benchmark.bed', pilot.CACHE / 'benchmark.vcf.gz')
                if donor == 'HG002' else (hg003.CACHE / BED_NAME, hg003.CACHE / (hg003.BENCH+'.vcf.gz')))
    intervals = defaultdict(list)
    with bed.open() as f:
        for line in f:
            chrom, a, b = line.split()[:3]
            intervals['chr'+chrom].append((int(a), int(b)))
    result = {}
    with pysam.VariantFile(str(vcf)) as variants:
        for chrom, group in sites.groupby('chrom'):
            confident = intervals[chrom]
            for tile in sorted(set(group.start // TILE)):
                lo, hi = tile*TILE, (tile+1)*TILE
                seq = fa.fetch(chrom, lo-150, hi+150).upper()
                records = list(variants.fetch(chrom[3:], lo-150, hi+150))
                for m in re.finditer(r'([ACGT])\1{3,}', seq):
                    s, e = lo-150+m.start(), lo-150+m.end()
                    if s < lo-80 or e > hi+100:
                        continue
                    i = bisect_right(confident, (s-3, float('inf'))) - 1
                    if i < 0 or confident[i][1] < e+3:
                        continue
                    overlaps = [v for v in records if v.start < e+3 and v.stop > s-4]
                    truth = 'reference'
                    if overlaps:
                        v = overlaps[0]
                        gt = v.samples[donor]['GT']
                        if not (len(overlaps) == 1 and v.pos == s and len(v.ref) == 2
                                and v.ref[1] == m[1] and v.alts == (v.ref[0],)
                                and 'PASS' in v.filter and gt in ((1, 1), (1, 0), (0, 1))):
                            continue
                        truth = 'hom' if gt == (1, 1) else 'het'
                    result[chrom, s] = (truth, (s, e, m[1], seq[m.start()-3:m.start()], seq[m.end():m.end()+3]))
    return result


def quality_removed(scores, loss, k):
    """Expected losses removed by excluding k lowest scores with uniform tie breaking."""
    if k == 0:
        return 0.
    threshold = np.partition(scores, k-1)[k-1]
    below = scores < threshold
    return loss[below].sum() + (k-below.sum()) * loss[scores == threshold].mean()


def compare(x, y, scores):
    # Signed deviations from reference length. Keep other lengths in the denominator.
    loss, flag = x == -1, y == -1
    n, k = len(x), int(flag.sum())
    removed = int((loss & flag).sum())
    q = quality_removed(scores, loss, k)
    return dict(n=n, losses=loss.sum(), flagged=k, both=removed, q_removed=q,
                neighbor_ref=(y == 0).sum(), loss_if_ref=(loss & (y == 0)).sum(),
                loss_if_other=(loss & (y != 0) & ~flag).sum())


def calls(reads, args):
    s, e = args[:2]
    result = {}
    for i, r in reads:
        if r.reference_start > s-3 or r.reference_end < e+3:
            continue
        _, length = pilot.classify(r, *args)
        if length is None:
            continue
        q = r.query_qualities
        score = -1
        if q is not None:
            pos = {p: j for j, p in r.get_aligned_pairs(matches_only=True)}
            quals = [q[pos[p]] for p in (*range(s-3, s), *range(e, e+3))]
            if 255 not in quals:
                score = min(quals)
        result[i] = (length-(e-s), score)
    return result


def analyze(job, collect=None):
    donor, run, header, chunks, sites, catalog_map = job
    rows, inventory = [], []
    assigned = set()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        path = folder/'header.bam'
        path.write_bytes(header + pilot.EOF)
        compact = folder/'compact.bam'
        with pysam.AlignmentFile(str(path)) as bam:
            with pysam.AlignmentFile(str(compact), 'wb', reference_names=bam.references,
                                     reference_lengths=bam.lengths):
                pass
        prefix = compact.read_bytes()[:-len(pilot.EOF)]
        for path, offset, last, ids in chunks:
            subset = sites.loc[ids]
            chrom = subset.chrom.iloc[0]
            tiles = set(subset.start // TILE)
            targets = set(subset.start)
            targets.update(s for (c, s), (truth, args) in catalog_map.items()
                           if c == chrom and s//TILE in tiles and truth != 'reference'
                           and s % TILE >= 3 and args[1]+3 <= (s//TILE+1)*TILE)
            targets = [s for s in sorted(targets) if (chrom, s) in catalog_map and (chrom, s) not in assigned]
            if not targets:
                continue
            end = max(catalog_map[chrom, s][1][1] for s in targets) + 3
            reads = pilot.read_window(path, prefix, offset, last, chrom, end, folder)
            by_bin = defaultdict(list)
            for i, read in enumerate(reads):
                for b in range(read.reference_start//128, read.reference_end//128+1):
                    by_bin[b].append((i, read))
            cache = {}

            def get(s):
                if s not in cache:
                    cache[s] = calls(by_bin[s//128], catalog_map[chrom, s][1])
                return cache[s]

            for s in targets:
                assigned.add((chrom, s))
                truth, args = catalog_map[chrom, s]
                target = get(s)
                for rev in (False, True):
                    key = dict(donor=donor, run=run, chrom=chrom, start=s, base=args[2],
                               length=args[1]-s, truth=truth, strand='-' if rev else '+')
                    selected = {i for i in target if reads[i].is_reverse == rev}
                    neighbors = []
                    for dist in range(1, 81):
                        p = s+dist if rev else s-dist
                        if (chrom, p) not in catalog_map:
                            continue
                        status, other = catalog_map[chrom, p]
                        if status == 'reference' and (other[1]+6 <= s or args[1]+6 <= p):
                            neighbors.append(p)
                    inventory.append(key | dict(dp=len(selected), deletions=sum(target[i][0] == -1 for i in selected),
                                                neighbors=len(neighbors)))
                    for rank, p in enumerate(neighbors, 1):
                        neighbor = get(p)
                        shared = sorted(selected.intersection(neighbor))
                        valid = [i for i in shared if target[i][1] >= 0]
                        x = np.array([target[i][0] for i in valid])
                        y = np.array([neighbor[i][0] for i in valid])
                        scores = np.array([target[i][1] for i in valid])
                        if collect and rank == 1 and len(valid) >= 25 and key['length'] == 4:
                            collect(key, args, catalog_map[chrom, p][1], reads, valid, x, y, scores)
                        rows.append(key | dict(neighbor=p, rank=rank, shared=len(shared),
                                               neighbor_length=len_run(catalog_map[chrom, p][1]))
                                    | compare(x, y, scores))
    print(run, len(inventory), len(rows), flush=True)
    return inventory, rows


def len_run(args):
    return args[1]-args[0]


def jobs_for_runs():
    son, father, plans = counts.inputs()
    jobs = []
    with pysam.FastaFile(str(pilot.FASTA)) as fa:
        for donor, sites in [('HG002', son), ('HG003', father)]:
            mapping = catalog(sites, donor, fa)
            for run, (header, chunks) in plans.items():
                if (run in hg003.RUNS) == (donor == 'HG003'):
                    jobs.append((donor, run, header, chunks, sites, mapping))
    return jobs


def main():
    jobs = jobs_for_runs()
    with ProcessPoolExecutor(4) as pool:
        inventory, pairs = zip(*pool.map(analyze, jobs))
    sites = pd.DataFrame(sum(inventory, []))
    archived = pd.read_table(pilot.ROOT/'results/c_controls/counts.tsv')
    for st, suffix in [('+', 'f'), ('-', 'r')]:
        ref = sites[(sites.strand == st) & (sites.truth == 'reference')]
        df = ref.merge(archived, on=['donor', 'run', 'chrom', 'start'], validate='1:1')
        if len(df) != len(ref) or not (df.dp == df['dp_'+suffix]).all() or not (
                df.deletions == df['del_'+suffix]).all():
            raise ValueError('Archived counts disagree')
    OUT.mkdir(exist_ok=True)
    for name, frame in [('sites', sites), ('pairs', pd.DataFrame(sum(pairs, [])))]:
        frame.to_csv(OUT/(name+'.tsv'), sep='\t', index=False, float_format='%.9f')


if __name__ == '__main__':
    main()
