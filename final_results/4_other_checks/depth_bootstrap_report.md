# Depth bootstrap: is blood noisier only because it has fewer reads?

**Test.** Randomly drop tumor reads until each tumor has the median blood depth
(keep each read with probability p, median p = 0.30), recompute the
error rate, repeat 100 times. Usable homopolymer sites only.

| | median reads per site | median error rate |
|---|---:|---:|
| Blood | 555 | 3.83% |
| Tumor, all reads | 1874 | 1.94% |
| Tumor, thinned to blood depth | 555 | 1.98% (95%: 1.96%–2.00%) |

Blood / tumor error ratio: **1.97x** with all reads, **1.93x** after thinning.

Sites where blood is worse than tumor: 385/421
with all reads, 384/421 after thinning.

**Result.** Depth does NOT explain the gap: thinned tumors keep the tumor error rate.

**Why.** An error rate is a share (wrong reads / all reads). Keeping a random subset
of reads keeps the share the same on average; fewer reads only make it noisier.
So read depth cannot create a 2x difference. The gap comes from the runs themselves
(blood run P897M vs tumor run 368OW: different chip loading, library prep, sample type).

Reproduce: `python scripts/depth_bootstrap.py`
