## Findings

Run on 2026-12-09 on master after the somatic speedup and the balanced-state BAF fix, with the tuned defaults: `--clonePenalty 100`, `--penaltyHigherCopy 1`, `--penaltyHigherCopyOneSegment 0.003`, `--minimumPurity 20`, `--minimumClone 0.15`. Data: `simulate_cohorts.py --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2`.

### Tuning of the clonal-structure penalties

The clone choice depends only on the per-CNA likelihoods from the first pass plus `--clonePenalty`. That made it possible to sweep `--clonePenalty` offline for every run of a 3 x 3 grid of `--penaltyHigherCopy` (0.3, 1, 3) x `--penaltyHigherCopyOneSegment` (0.003, 0.01, 0.03). Samples with the right clone structure, out of 40:

| clonePenalty | 25 | 50 | 75 | 100 | 150 | 300 (old) |
|---|---|---|---|---|---|---|
| old penalties (1, 0.01) | 30 | 30 | 30 | 30 | 29 | 27 |
| best of the grid | 31 | 31 | 31 | 31 | 30 | 28 |

- `--clonePenalty` is the lever that matters. At 300, merging two clones almost always wins over adding a third one.
- At 25, single-clone tumors start getting spurious subclones once `--penaltyHigherCopy` is 3 or `--penaltyHigherCopyOneSegment` is 0.03 (up to 13 spurious clones).
- 100 is the most stable value of the range: 29-31 in every grid cell, with 1-3 spurious clones.
- The two copy-number penalties change the result by at most one sample. `--penaltyHigherCopyOneSegment` 0.003 was at least as good as 0.01 in every cell but one (clonePenalty 25 with penaltyHigherCopy 3), so it is the new default; `--penaltyHigherCopy` stays at 1.

Full runs (40 pairs):

| | old defaults (300, 1, 0.01) | clonePenalty 100 | + OneSegment 0.003 (new defaults) |
|---|---|---|---|
| right clone structure, 1/2/3 clones | 18/8/1 = 27 | 18/8/4 = 30 | 18/9/4 = 31 |
| true clones found / spurious | 56/73, 3 | 62/73, 2 | 63/73, 1 |
| CN correct among found CNAs | 94.9% | 95.3% | 95.5% |
| per-CNA clonality MAE | 0.026 | 0.021 | 0.021 |
| target precision | 0.994 | 0.993 | 0.993 |

### What still limits subclones: the first-pass BAF QC

In the first pass, CNAs with clonality below `--clonalityForChecking` (0.4) are removed unless their BAF deviation is significant. In the run with the old defaults that check removed 54 CNAs, and 53 of them were real subclonal CNAs (true cell fractions 0.15-0.56). Balanced gains (2/2) show no BAF shift, so they are always removed. Their clones then never enter the clone search. This is not one of the three penalties, so the default is unchanged, but with the new defaults:

| `--clonalityForChecking` | 0.4 (default) | 0.25 | 0.15 |
|---|---|---|---|
| right clone structure | 31 | 32 | 32 |
| true clones found / spurious | 63, 1 | 65, 1 | 66, 2 |
| CN correct among found | 95.5% | 96.1% | 95.9% |
| target precision | 0.993 | 0.993 | 0.990 |

On real data this QC protects against noise-driven low-clonality calls, so lowering it is worth trying only on clean data.

### Remaining errors

Clones at 0.15-0.17 (TN01, TN16, TN21, TN39) sit at the `--minimumClone` edge and are mostly missed. Some middle clones are still merged (TN02 0.52, TN35 0.49), and TN03 (0.33) and TN24 (0.23) lose their subclone to the BAF QC. TN13 still gets one spurious 0.15 clone (a false LOH on chr17).
