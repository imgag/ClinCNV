## Findings

Rerun on 2026-12-10. **Current version**: master after PR #24 (`9f70ba8`), with the defaults `--clonePenalty 100`, `--penaltyHigherCopy 1`, `--penaltyHigherCopyOneSegment 0.003`, `--penaltyUnusualCN 100`, `--minimumPurity 20`, `--minimumClone 0.15`, `--clonalityForChecking 0.3`, no `--denoise`. The tables of the tuning sections below were measured on the way there (each says with which version); the summary above and the "What changed" table are from the rerun. **Earliest version**: commit `27cb0dd`, the code as it was when this repository was created, before any of the changes below, run with its own defaults. To run at all on R 4.x it needed two crash fixes that change nothing else (`if()` on a vector, an error since R 4.2: `bafSegmentation.R` as in `79e8381`, and `identical(allowedChroms, "")` in `lengthBasedNormalization`). Data: `simulate_cohorts.py --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2` (on-target and BAF only, the same files for both versions).

### What changed since the earliest version

| | earliest | current |
|---|---|---|
| target precision | 0.835 | 0.991 |
| copy number correct among found CNAs | 93.1% | 97.3% |
| balanced gains (2/2) with the right copy number | 83 / 112 | 108 / 112 |
| purity MAE / max error | 0.042 / 0.471 | 0.008 / 0.032 |
| per-CNA clonality MAE | 0.035 | 0.014 |
| single-clone tumors reported with one clone | 0 / 18 | 18 / 18 |
| samples with the right clone structure | 10 / 40 | 32 / 40 |
| calling time per pair (this container) | ~12 min | ~16 s |

- The earliest version always reports at least two clones: every one of the 18 single-clone tumors gets a spurious second clone, usually 0.025 above the real one (e.g. 0.725 and 0.7), sometimes far away (TN19: 0.975 next to the true 0.5, which is where the 0.471 purity error comes from). Fixed in PR #5 (single clone allowed, minimum purity and minimum clone size).
- Precision 0.835 -> 0.991 comes mostly from the halved BAF likelihood of balanced states (PR #8), which made the earliest version call false whole-arm LOH and allelic imbalance at low clonality; the fixes of PR #5 (purity column indices, clone search) add the rest.
- The clonal-structure penalties were retuned in PR #9 and `--penaltyUnusualCN` was added in PR #17 (below); copy numbers improved mostly through the latter.
- PR #24 fixed the choice of baseline arms (`determineAllowedChroms`): with 6 or more BAF-clean arms the BAF filter was dropped and very aneuploid tumors could get a loss as baseline. On this cohort it raises sensitivity 0.976 -> 0.983 and CN correct 96.3% -> 97.3% with the same 32 clone structures (details in [baseline_arms.md](baseline_arms.md)).
- The time is the calling step only (data preparation is ~1 min for both). The earliest version ran with 6-7 processes at once and the current one with 3, so this is not a controlled timing, but the ~10x somatic speedup of PR #7 is the main reason.

A true clone counts as found within 0.05 of an inferred clonality; since this run the clone structure also has to have the right number of clones, otherwise the earliest version's duplicate clones (0.725 next to 0.7) counted as right. For the current version the number is the same either way.

### Tumor-only vs. tumor-normal

Same 40 tumors, current version, `--onlyTumor` with the 40 normals as the background (input: `normal.cov` and `tumor.cov` pasted side by side, tumor BAF files only; one process, ~8 min). Tumor-only is about as good as tumor-normal: target precision 0.996 vs. 0.991, 33 vs. 32 samples with the right clone structure, 67 vs. 65 true clones found, but per-CNA clonality is less exact (MAE 0.031 vs. 0.014) and CN correct slightly lower (96.8% vs. 97.3%). Don't read this as tumor-only being the better mode on real data: the simulation has no pair-specific artefacts (batch, GC or library effects shared by a tumor and its normal) that a matched normal cancels, so here a single matched normal only adds its own Poisson noise, while tumor-only compares against the median of 40 normals. Also, the tumor's own normal is in the background, and targets in germline CNVs are left out of the tumor-only counts. What the comparison does show is that tumor-only mode works end to end on these tumors and recovers the clone structure as well as tumor-normal.

The background does not have to be normals. The same 40 tumors run with only themselves as the background (`--normal tumor.cov`, no normals at all) give practically the same result as with the normal background: target precision 0.996 in both, CN correct 96.7% vs. 96.8%, purity MAE 0.008 vs. 0.006, true clones found 68 vs. 67, right clone structure 34 vs. 33 of 40. In this simulation the CNAs are placed at random, so no region is altered in more than a few tumors and the per-region medians stay at the diploid level; with recurrent, frequent CNAs (the same arm gained in a large part of the cohort) a tumor background would shift there, which this benchmark does not test.

### Systematic noise (`--denoise`)

The tables above the findings: with simulated systematic noise, tumor-normal loses mostly short CNAs (target sensitivity 0.983 -> 0.924, focal CNAs found 84%) and `--denoise 1` brings it back to 0.975 (focal 99%) at the same precision; tumor-only goes 0.988 -> 0.960 -> 0.985. Clone structures are about the same (tumor-normal 32 / 30 / 31, tumor-only 33 in all runs), and copy numbers of the found CNAs are right slightly less often with denoising (96.7% -> 95.5% in tumor-normal), mostly n/1 against (n+1)/1 in a smaller clone. On noise-free data `--denoise` changes practically nothing. Genome-wide plots, the matrix-level check and cohorts with arm-level and recurrent CNAs: [systematic_noise_removal_performance.md](systematic_noise_removal_performance.md).

### Tuning of the clonal-structure penalties

Measured with the version of PR #9 (before `--penaltyUnusualCN` and the baseline fix). The clone choice depends only on the per-CNA likelihoods from the first pass plus `--clonePenalty`. That made it possible to sweep `--clonePenalty` offline for every run of a 3 x 3 grid of `--penaltyHigherCopy` (0.3, 1, 3) x `--penaltyHigherCopyOneSegment` (0.003, 0.01, 0.03). Samples with the right clone structure, out of 40:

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

### The first-pass BAF QC (`--clonalityForChecking`)

Measured with the version of PR #10. In the first pass, CNAs with clonality below `--clonalityForChecking` are removed unless their BAF deviation is significant. With the old default 0.4 that check removed 54 CNAs in the run with the old penalties, and 53 of them were real subclonal CNAs (true cell fractions 0.15-0.56). Balanced gains (2/2) show no BAF shift, so they are always removed below the threshold, and their clones then never enter the clone search. The default is now 0.3, a compromise for noisy real data, where this QC protects against noise-driven low-clonality calls. On this cohort 0.3 gives the same result as 0.4:

| `--clonalityForChecking` | 0.4 (old) | 0.3 (new default) | 0.25 | 0.15 |
|---|---|---|---|---|
| right clone structure | 31 | 31 | 32 | 32 |
| true clones found / spurious | 63, 1 | 63, 1 | 65, 1 | 66, 2 |
| CN correct among found | 95.5% | 95.5% | 96.1% | 95.9% |
| target precision | 0.993 | 0.993 | 0.993 | 0.990 |

### Prior against unusual copy-number states (`--penaltyUnusualCN`)

Measured on 2026-12-10 with the version of PR #17 (before the baseline fix), same 40 pairs, all other defaults as above. Where a middle clone was merged (TN02, TN35), its CNAs were re-explained in the lower clone with higher copy numbers: 2/1 at 0.49 became 3/1 at 0.25, 3/1 at 0.52 became 5/1 at 0.25, 2/2 at 0.49 became 3/3 at 0.25. For n/1 and n/n this is exact: n/1 at cell fraction f and 2/1 at (n-1)f give the same coverage and the same BAF, so only the priors decide, and the old copy-number penalties cost a few units per CNA against `--clonePenalty` 100. The new penalty applies to states that need two independent events (both alleles changed, except 0/0, 2/0, 2/2), one penalty per CNA, in segmentation and in the clone search.

| `--penaltyUnusualCN` | 0 (before) | 10 | 30 | 100 (new default) | 300 |
|---|---|---|---|---|---|
| right clone structure, 1/2/3 clones | 18/9/4 = 31 | 31 | 31 | 18/9/5 = 32 | 32 |
| true clones found / spurious | 63 / 1 | 63 / 1 | 63 / 1 | 64 / 1 | 64 / 1 |
| target sensitivity / precision | 0.976 / 0.993 | same | same | same | same |
| CN correct among found CNAs | 95.5% | 95.8% | 95.9% | 96.3% | 96.3% |
| calls in an unusual state | 14 / 897 | 2 | 1 | 0 | 0 |

- TN35 gets its middle clone back at 100 (0.825, 0.5, 0.225), because its 2/2 CNA at 0.49 can no longer be a 3/3 at 0.25.
- Copy numbers improve mainly for amplifications (exact major/minor right 63 -> 72 of 80; before, short amplifications were often called with an amplified minor allele, e.g. 8/4 or 6/3 instead of 11/1 or 8/1) and balanced gains 2/2 (102 -> 106 of 112).
- TN02 still merges its 0.52 clone: there the alternative explanation is 5/1 and 3/1 at 0.25, which this penalty does not touch (one-allele amplifications stay unpenalised, so that a 15/1 amplification is not unexpected). Making high copy numbers of one allele more expensive per region does not help either: `--penaltyHigherCopyOneSegment` 0.03 or 0.1 together with `--penaltyUnusualCN` 100 gives 31/40, because the same equivalence then works the other way and TN40 gets a spurious 0.9 clone (3/1 at 0.45 becomes 2/1 at 0.9).
- Tumor-only (12 simulated tumors, seed 5): same sensitivity, precision and clone calls; 4 calls change, all to the simulated state (6/2 -> 7/1, 8/2 -> 9/1, 5/2 -> 6/1, 3/0 -> 2/1).
- Real tumors with whole-genome doubling have many 3/2-like states; for them set `--penaltyUnusualCN 0`. This was not tested here (the simulation has no whole-genome doubling).

### Remaining errors

The 8 tumors with a wrong clone structure in the rerun: clones at 0.15-0.17 (TN01, TN16, TN21, TN39) sit at the `--minimumClone` edge and are missed (TN39 loses its 0.26 clone too). A middle clone is still merged in TN02 (0.52), and TN03 (0.33) loses its subclone to the BAF QC. TN13 (0.15) and TN30 (0.2) get one spurious low clone each, with a few false calls (precision 0.87 and 0.91).

### Off-target coverage (separate cohort)

`simulate_cohorts.py --n 25 --seed 1` with its default off-targets (100 kb bins, ~0.05x, see `doc/simulation_testing.md`); 29,099 targets, i.e. about one target per 100 kb, so the off-target bins add little resolution here. Before this change both somatic modes crashed with off-targets: tumor-only as soon as no off-target bin was filtered at reading (`x[-integer(0),]` empties the table), tumor-normal on chromosomes without off-target bins (chrY). With the crashes fixed, three off-target bugs were found and fixed too: the low-coverage filter for off-target bins used the on-target bed (this dropped the chrY bins), the "systematically low coverage" filter was computed on on-target data and its row numbers removed from the off-target table, and in tumor-only and germline mode the off-target coverage was divided by the on-target medians.

| | tumor-normal, on-target only | + off-targets (bugs) | + off-targets (fixed) |
|---|---|---|---|
| target sensitivity / precision | 0.962 / 0.993 | 0.963 / 0.993 | 0.963 / 0.993 |
| CN correct among found | 97.6% | 97.9% | 97.9% |
| purity MAE | 0.014 | 0.009 | 0.009 |
| right clone structure | 20 / 25 | 21 / 25 | 21 / 25 |

| | tumor-only, on-target only | + off-targets (bugs) | + off-targets (fixed) |
|---|---|---|---|
| target sensitivity / precision | 0.979 / 0.993 | 0.982 / 0.992 | 0.980 / 0.990 |
| events found | 683 / 726 | 700 / 726 | 700 / 726 |
| germline CNVs found | 62 / 87 | 78 / 87 | 79 / 87 |
| CN correct among found | 95.3% | 96.0% | 95.3% |

Off-targets mainly help the short germline CNVs in tumor-only mode. The three bug fixes change little on this data (in tumor-normal only the male chrY bins come back; in tumor-only TO01 loses precision, 0.993 -> 0.936, and TO11 gets a spurious 0.15 clone, while most samples gain slightly), so the fixes are for correctness, not for these numbers. On real off-target data, with stronger GC and mappability effects than this simulation, using the right medians should matter more; that was not tested here.
