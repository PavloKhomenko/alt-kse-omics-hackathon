import re
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'BioHackathon_ALT_2026'
OUT = ROOT / 'results' / 'warmup_homopolymers.tsv'
MIN_LEN, PAD, FLANK = 4, 20, 10
RUN = re.compile(r'A{%d,}|C{%d,}|G{%d,}|T{%d,}' % ((MIN_LEN,) * 4))
COLS = ['chrom', 'start', 'end', 'name', 'score', 'extra']


def find_runs(seq):
    """(offset, length, base) of every homopolymer >= MIN_LEN in seq."""
    return [(m.start(), len(m.group()), m.group()[0]) for m in RUN.finditer(seq.upper())]


def load_panel():
    panel = pd.read_csv(DATA / 'OncoPanel_Hotspot_210_Designed.bed', sep='\t', skiprows=1, names=COLS)
    hot = pd.read_csv(DATA / 'hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed', sep='\t', skiprows=1, names=COLS)
    hot['gene'] = hot.extra.str.split('_').str[1]  # CHP2_<GENE>_<n>
    m = panel.reset_index().merge(hot[['chrom', 'start', 'end', 'gene']], on='chrom', suffixes=('', '_h'))
    m = m[(m.start_h < m.end) & (m.end_h > m.start)]
    panel['gene'] = m.groupby('index').gene.agg(lambda g: '/'.join(sorted(set(g)))).reindex(panel.index).fillna('.')
    return panel


def find_homopolymers(panel, fasta):
    rows = []
    for a in panel.itertuples():
        s0 = max(0, a.start - PAD - FLANK)
        seq = fasta.fetch(a.chrom, s0, a.end + PAD + FLANK).upper()
        for off, n, base in find_runs(seq):
            st, en = s0 + off, s0 + off + n
            if st < a.end and en > a.start:
                rows.append(dict(chrom=a.chrom, start=st, end=en, base=base, length=n, gene=a.gene, amplicon=a.name,
                                 dist_to_edge=min(st - a.start, a.end - en),
                                 left_flank=seq[max(0, off - FLANK):off], right_flank=seq[off + n:off + n + FLANK]))
    hp = pd.DataFrame(rows)
    hp = (hp.groupby(['chrom', 'start', 'end'], as_index=False, sort=False)
            .agg(base=('base', 'first'), length=('length', 'first'), gene=('gene', 'first'),
                 amplicon=('amplicon', ','.join), dist_to_edge=('dist_to_edge', 'max'),
                 left_flank=('left_flank', 'first'), right_flank=('right_flank', 'first')))
    hp['crosses_edge'] = hp.dist_to_edge < 0
    hp['region'] = hp.chrom + ':' + (hp.start + 1).astype(str) + '-' + hp.end.astype(str)
    chrom_order = {f'chr{c}': i for i, c in enumerate([*range(1, 23), 'X', 'Y', 'M'])}
    hp = hp.sort_values(['length', 'chrom', 'start'], ascending=[False, True, True],
                        key=lambda s: s.map(chrom_order) if s.name == 'chrom' else s, ignore_index=True)
    hp.insert(0, 'rank', hp.index + 1)
    return hp


def selfcheck():
    assert find_runs('ACAAAAGTTTTTCGGG') == [(2, 4, 'A'), (7, 5, 'T')]
    assert find_runs('aaaa') == [(0, 4, 'A')]  # hg19 soft-masks repeats in lower case
    assert find_runs('AAANNNN') == []


if __name__ == '__main__':
    selfcheck()
    panel = load_panel()
    with pysam.FastaFile(str(DATA / 'hg19.fasta')) as fa:
        hp = find_homopolymers(panel, fa)
    OUT.parent.mkdir(exist_ok=True)
    hp.to_csv(OUT, sep='\t', index=False)
    print(f'{len(hp)} homopolymers >= {MIN_LEN} in {hp.amplicon.str.split(",").explode().nunique()}/{len(panel)} amplicons -> {OUT.relative_to(ROOT)}')
    print('by length:', hp.length.value_counts().sort_index().to_dict())
    print('by base:  ', hp.base.value_counts().to_dict())
    print(hp.head(20).to_string(index=False))
