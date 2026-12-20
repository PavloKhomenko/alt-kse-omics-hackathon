"""Extract anonymous GIAB training data into the local work directory."""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from giab_neighbors import analyze, jobs_for_runs, pilot, OUT

CACHE = pilot.ROOT/'work/panel_ml'
BASE = ['flank_q', 'reverse', 'read_base', 'offset', 'clip', 'mapq']
CONTEXT = ['distance', 'previous_length', 'previous_loss']
FIELDS = BASE + CONTEXT + ['loss']


def observations(args, other, reads, valid, x, y, scores):
    s, end, base = args[:3]
    p, e = other[:2]
    for i, delta, prior, q in zip(valid, x, y, scores, strict=True):
        r = reads[i]
        rev = r.is_reverse
        offset = r.reference_end-end if rev else s-r.reference_start
        clip = any(op in (4, 5) for op, size in r.cigartuples)
        yield (q, rev, ('TGCA' if rev else 'ACGT').index(base), offset, clip, r.mapping_quality,
               abs(s-p), e-p, prior == -1, delta == -1)


def extract(job):
    run = job[1]
    rows = []

    def collect(key, args, other, *data):
        prefix = (int(key['chrom'][3:]), key['start'], int(key['truth'] != 'reference'))
        rows.extend(prefix + row for row in observations(args, other, *data))

    analyze(job, collect)
    frame = pd.DataFrame(rows, columns=['chrom', 'start', 'variant', *FIELDS], dtype=np.int32)
    archive = pd.read_table(OUT/'pairs.tsv').query('run == @run and length == 4 and rank == 1 and n >= 25')
    if (len(frame), frame.loss.sum(), frame.previous_loss.sum()) != (
            archive.n.sum(), archive.losses.sum(), archive.flagged.sum()):
        raise ValueError(run)
    np.save(CACHE/(run+'.npy'), frame.to_numpy())


if __name__ == '__main__':
    CACHE.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(extract, jobs_for_runs()))
