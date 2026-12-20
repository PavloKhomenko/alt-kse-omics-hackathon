"""Local same-read features for retrospective ALT 4→3 scoring."""
from concurrent.futures import ProcessPoolExecutor
import re

import numpy as np
import pandas as pd
import pysam

from count_homopolymer_lengths import BAMS, FASTA, MIN_MAPQ, RES
from giab_neighbors import calls
from panel_read_data import CACHE, observations


def context(fa, chrom, s, rev):
    seq = fa.fetch(chrom, s-125, s+125).upper()
    runs = {}
    for match in re.finditer(r'([ACGT])\1{3,}', seq):
        i, j = match.span()
        if i >= 3 and j <= len(seq)-3:
            runs[i-125] = (s+i-125, s+j-125, match[1], seq[i-3:i], seq[j:j+3])
    if runs[0][1] != s+4:
        raise ValueError((chrom, s))
    for d in range(1, 81):
        p = d if rev else -d
        if p in runs and (runs[p][1]+6 <= s or p >= 10):
            return runs[0], runs[p]
    return None


def extract(path):
    sites = pd.read_table(RES/'recurrence/alt_scores.tsv')
    rows = []
    with pysam.AlignmentFile(str(path)) as bam, pysam.FastaFile(str(FASTA)) as fa:
        for site in sites.itertuples():
            s = site.start
            for rev in [False, True]:
                pair = context(fa, site.chrom, s, rev)
                if not pair:
                    continue
                reads = [r for r in bam.fetch(site.chrom, s-3, s+7)
                         if r.is_reverse == rev and r.mapping_quality >= MIN_MAPQ
                         and not (r.is_secondary or r.is_supplementary or r.is_unmapped)]
                target, other = [calls(list(enumerate(reads)), args) for args in pair]
                valid = sorted(i for i in target.keys() & other.keys() if target[i][1] >= 0)
                if len(valid) < 25:
                    continue
                x = [target[i][0] for i in valid]
                y = [other[i][0] for i in valid]
                scores = [target[i][1] for i in valid]
                prefix = int(site.chrom[3:]), s
                rows.extend(prefix+row for row in observations(*pair, reads, valid, x, y, scores))
    np.save(CACHE/(path.stem+'.npy'), np.asarray(rows, dtype=np.int32))


if __name__ == '__main__':
    CACHE.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(extract, sorted(BAMS.glob('*.bam'))))
