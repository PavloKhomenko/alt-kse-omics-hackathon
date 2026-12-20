"""Collect the warm-up (part 1) and cohort-stability (part 2) results into submission/.

Copies the result files unchanged and adds one summary table, least_stable_sites.tsv:
one row per homopolymer, ranked by tumor instability (usable sites first, excluded last).

    python scripts/make_submission.py
"""
import shutil
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / 'results'
OUT = ROOT / 'submission'

PART1 = ['warmup_homopolymers.tsv']
PART2 = ['homopolymer_hotspots_strict.bed', 'homopolymer_hotspots.bed', 'hp_cohort_stats.tsv',
         'hp_sample_alleles.tsv', 'hp_length_counts.tsv', 'hp_site_qc.tsv', 'hp_read_filter.tsv',
         'alignment_qc.tsv', 'amplicon_depth.tsv']
SITE = ['chrom', 'start', 'end']


def least_stable(stats, qc):
    per_site = stats.drop_duplicates(['group', *SITE])
    inst = per_site.pivot_table(index=SITE, columns='group', values='instability')
    inst = inst.rename(columns=lambda g: f'instability_{g}').reset_index()

    alt = stats[stats.length != stats.ref_length].copy()
    alt['delta'] = alt.length - alt.ref_length
    top = (alt.sort_values('af_median', ascending=False).drop_duplicates(['group', *SITE])
              .pivot_table(index=SITE, columns='group', values=['delta', 'af_median'], aggfunc='first'))
    top.columns = [f'top_alt_{"af" if v == "af_median" else "delta"}_{g}' for v, g in top.columns]
    top = top.reset_index()

    site = qc[[*SITE, 'gene', 'amplicon', 'base', 'ref_length', 'status', 'reasons', 'flags']]
    t = site.merge(inst, on=SITE, how='left').merge(top, on=SITE, how='left')
    t['_excluded'] = t.status != 'usable'
    t = t.sort_values(['_excluded', 'instability_tumor'], ascending=[True, False], na_position='last')
    t.insert(0, 'rank', range(1, len(t) + 1))
    cols = ['rank', *SITE, 'gene', 'amplicon', 'base', 'ref_length', 'status',
            'instability_tumor', 'instability_blood',
            'top_alt_delta_tumor', 'top_alt_af_tumor', 'top_alt_delta_blood', 'top_alt_af_blood',
            'reasons', 'flags']
    return t[cols]


def main():
    for sub, files in [('part1_warmup', PART1), ('part2_cohort_stability', PART2)]:
        d = OUT / sub
        d.mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copy2(RES / f, d / f)
    stats = pd.read_csv(RES / 'hp_cohort_stats.tsv', sep='\t')
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t')
    t = least_stable(stats, qc)
    t.to_csv(OUT / 'part2_cohort_stability' / 'least_stable_sites.tsv', sep='\t', index=False,
             float_format='%.4f')
    print(t.head(10).to_string(index=False))
    print(f'{len(t)} sites, {(t.status == "usable").sum()} usable -> {OUT}')


if __name__ == '__main__':
    main()
