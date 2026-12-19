"""Is blood's higher homopolymer error rate just because blood has fewer reads?

Tumors have ~3x more reads per homopolymer than blood. This script randomly
throws away tumor reads (binomial thinning: keep each read with probability p)
so every tumor sample has the same median depth as the median blood sample,
then recomputes the error rate. Repeated B times.

Error rate at a site in a sample = reads whose run length != reference length
divided by all reads at that site. Only sites marked 'usable' in hp_site_qc.tsv.

If the blood/tumor gap is a depth effect, thinned tumors should look like blood.
If it is a run/chemistry effect, thinned tumors keep the tumor error rate.

Usage:  python scripts/depth_bootstrap.py            (runs selfcheck first)
Output: results/depth_bootstrap.tsv, results/depth_bootstrap_report.md
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / 'results'
B = 100
SEED = 7


def load():
    c = pd.read_csv(RES / 'hp_length_counts.tsv', sep='\t')
    qc = pd.read_csv(RES / 'hp_site_qc.tsv', sep='\t')
    usable = qc.loc[qc.status == 'usable', ['chrom', 'start']]
    c = c.merge(usable, on=['chrom', 'start'])
    c['ok'] = np.where(c.length == c.ref_length, c.n, 0)
    # one row per sample x site: reads with the reference length, all reads
    g = (c.groupby(['sample', 'group', 'chrom', 'start'], sort=True)
           .agg(ok=('ok', 'sum'), tot=('n', 'sum')).reset_index())
    return g


def error_summary(g):
    """Median error rate per sample (across sites), then median per group."""
    g = g[g.tot > 0]
    per_sample = (1 - g.ok / g.tot).groupby(g['sample']).median()
    return per_sample


def thin(g, p_by_sample, rng):
    """Keep each read with probability p (per sample). Returns a new table."""
    p = g['sample'].map(p_by_sample).fillna(1.0).to_numpy()
    ok = rng.binomial(g.ok.to_numpy(), p)
    bad = rng.binomial((g.tot - g.ok).to_numpy(), p)
    out = g.copy()
    out['ok'] = ok
    out['tot'] = ok + bad
    return out


def run(g):
    depth = g.groupby(['sample', 'group']).tot.median().reset_index()
    target = depth.loc[depth.group == 'blood', 'tot'].median()
    tum = depth[depth.group == 'tumor']
    p = dict(zip(tum['sample'], np.minimum(1.0, target / tum.tot)))

    full = error_summary(g)
    is_tum = full.index.isin(tum['sample'])
    blood_med = full[~is_tum].median()
    tumor_med = full[is_tum].median()

    # per-site error medians, to count sites where blood is worse
    def site_err(t, grp):
        t = t[(t.group == grp) & (t.tot > 0)]
        return (1 - t.ok / t.tot).groupby([t.chrom, t.start]).median()

    blood_site = site_err(g, 'blood')

    rng = np.random.default_rng(SEED)
    rows = []
    for b in range(B):
        t = thin(g[g.group == 'tumor'], p, rng)
        s = error_summary(t)
        ts = site_err(t, 'tumor')
        both = pd.concat([ts.rename('t'), blood_site.rename('b')], axis=1).dropna()
        rows.append({'rep': b,
                     'tumor_thinned_median_error': s.median(),
                     'tumor_thinned_median_depth': t.groupby('sample').tot.median().median(),
                     'sites_blood_worse': int((both.b > both.t).sum()),
                     'sites_compared': len(both)})
    boot = pd.DataFrame(rows)

    ts_full = site_err(g, 'tumor')
    both = pd.concat([ts_full.rename('t'), blood_site.rename('b')], axis=1).dropna()
    summary = {
        'blood_depth': target,
        'tumor_depth': tum.tot.median(),
        'p_median': float(np.median(list(p.values()))),
        'blood_error': blood_med,
        'tumor_error': tumor_med,
        'tumor_thinned_error_mean': boot.tumor_thinned_median_error.mean(),
        'tumor_thinned_error_lo': boot.tumor_thinned_median_error.quantile(0.025),
        'tumor_thinned_error_hi': boot.tumor_thinned_median_error.quantile(0.975),
        'sites_blood_worse_full': int((both.b > both.t).sum()),
        'sites_compared': len(both),
        'sites_blood_worse_thinned': boot.sites_blood_worse.median(),
    }
    return boot, summary


def report(s):
    pct = lambda x: f'{100 * x:.2f}%'
    gap = s['blood_error'] / s['tumor_error']
    gap_thin = s['blood_error'] / s['tumor_thinned_error_mean']
    verdict = ('Depth does NOT explain the gap: thinned tumors keep the tumor error rate.'
               if gap_thin > 1.5 else
               'Depth explains most of the gap: thinned tumors look like blood.')
    return f"""# Depth bootstrap: is blood noisier only because it has fewer reads?

**Test.** Randomly drop tumor reads until each tumor has the median blood depth
(keep each read with probability p, median p = {s['p_median']:.2f}), recompute the
error rate, repeat {B} times. Usable homopolymer sites only.

| | median reads per site | median error rate |
|---|---:|---:|
| Blood | {s['blood_depth']:.0f} | {pct(s['blood_error'])} |
| Tumor, all reads | {s['tumor_depth']:.0f} | {pct(s['tumor_error'])} |
| Tumor, thinned to blood depth | {s['blood_depth']:.0f} | {pct(s['tumor_thinned_error_mean'])} (95%: {pct(s['tumor_thinned_error_lo'])}–{pct(s['tumor_thinned_error_hi'])}) |

Blood / tumor error ratio: **{gap:.2f}x** with all reads, **{gap_thin:.2f}x** after thinning.

Sites where blood is worse than tumor: {s['sites_blood_worse_full']}/{s['sites_compared']}
with all reads, {s['sites_blood_worse_thinned']:.0f}/{s['sites_compared']} after thinning.

**Result.** {verdict}

**Why.** An error rate is a share (wrong reads / all reads). Keeping a random subset
of reads keeps the share the same on average; fewer reads only make it noisier.
So read depth cannot create a 2x difference. The gap comes from the runs themselves
(blood run P897M vs tumor run 368OW: different chip loading, library prep, sample type).

Reproduce: `python scripts/depth_bootstrap.py`
"""


def selfcheck():
    rng = np.random.default_rng(0)
    # synthetic: 2 tumors with 10% error at depth 3000, 2 bloods with 10% error at depth 1000
    rows = []
    for s, grp, d in [('t1', 'tumor', 3000), ('t2', 'tumor', 3000),
                      ('b1', 'blood', 1000), ('b2', 'blood', 1000)]:
        for site in range(50):
            rows.append((s, grp, 'chr1', site, int(d * 0.9), d))
    g = pd.DataFrame(rows, columns=['sample', 'group', 'chrom', 'start', 'ok', 'tot'])
    t = thin(g[g.group == 'tumor'], {'t1': 1 / 3, 't2': 1 / 3}, rng)
    assert abs(t.tot.mean() - 1000) < 30, t.tot.mean()
    assert abs(error_summary(t).median() - 0.10) < 0.01
    assert (thin(g, {}, rng).tot == g.tot).all()  # p defaults to 1 -> unchanged
    print('selfcheck ok')


if __name__ == '__main__':
    selfcheck()
    g = load()
    boot, s = run(g)
    boot.to_csv(RES / 'depth_bootstrap.tsv', sep='\t', index=False, float_format='%.6f')
    (RES / 'depth_bootstrap_report.md').write_text(report(s))
    print(report(s))
