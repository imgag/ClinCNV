# Technical testing with simulated cohorts

`helper_scripts/simulate_cohorts.py` writes deliberately rough synthetic data
(a technical check, not a biological model) with a known truth, and
`helper_scripts/compare_simulation.py` compares ClinCNV output with that truth.

## Model

* **bed**: equally spaced 120 bp targets over all chromosomes of
  `cytobandsHG38.txt` (centromere bands skipped), random GC in [0.35, 0.65].
  Default 30,000 targets, i.e. one target per ~100 kb.
* **coverage**: `Poisson(sample_depth * target_efficiency * CN / 2)`;
  `target_efficiency ~ Gamma(20, 1/20)` is shared by all samples.
* **germline**: random sex; ~3 germline CNVs per sample (het del, hom del, dup; 4-30 targets).
* **tumor**: copy of its normal plus somatic CNAs on autosomes. Purity in
  [0.4, 0.95], 1 or 2 clones (subclone = purity x U(0.35, 0.65)), 10-30 long
  CNAs (2-20 Mb; 1/0, 2/1, 2/0, 3/1, 2/2), 2 homozygous deletions and 2
  amplifications (CN 8-12) of 10-15 targets, all within one chromosome arm.
  Expected CN in a cell fraction f: `(1 - f) * 2 + f * (major + minor)`.
* **BAF**: one SNV on ~30% of targets; het (60%) or hom-alt (40%) in the
  normal; SNVs absent from the germline (male chrX/Y alt on the missing copy,
  germline deletions) are not written. Depth ~ Poisson, alt reads ~
  Binomial(depth, expected alt fraction). `--het-balance` (default 0.5) sets
  the BAF of a balanced het SNV; real data is closer to 0.48.

## Running

```
python3 helper_scripts/simulate_cohorts.py --out sim --n 25 --seed 1    # ~3 s

Rscript clinCNV.R --normal sim/germline/normal.cov --bed sim/bed.bed --out res_gl --hg38 --folderWithScript $PWD
Rscript clinCNV.R --normal sim/tumor_normal/normal.cov --tumor sim/tumor_normal/tumor.cov \
  --pair sim/tumor_normal/pairs.txt --bafFolder sim/tumor_normal/bafs --bed sim/bed.bed --out res_tn --hg38 --folderWithScript $PWD
Rscript clinCNV.R --normal sim/tumor_only/normal.cov --onlyTumor --bafFolder sim/tumor_only/bafs \
  --bed sim/bed.bed --out res_to --hg38 --folderWithScript $PWD

python3 helper_scripts/compare_simulation.py --sim sim --mode germline     --res res_gl
python3 helper_scripts/compare_simulation.py --sim sim --mode tumor_normal --res res_tn
python3 helper_scripts/compare_simulation.py --sim sim --mode tumor_only   --res res_to
```

`tumor_only/normal.cov` holds 25 background normals and the 25 tumors together,
as `--onlyTumor` expects. The tumor-normal run takes ~3 min per pair; it can be
split by running several processes with subsets of `pairs.txt` (use a separate
copy of the BAF folder per process, ClinCNV writes into it).

## Results on seed 1 (2026-12-09, 29,099 targets)

| cohort | events found | CN correct | target precision | clonality MAE |
|---|---|---|---|---|
| germline (25) | 89/89 | 100% | 1.000 | - |
| tumor-normal (25 pairs) | 578/595 | 94% | 0.786 | 0.039 |
| tumor-only (25 + 25 background) | 677/726 | 93% | 0.698 | 0.061 |

Purity/clonality, tumor-normal: the main clone is found within 0.025 in 24 of
25 tumors, but every one of the 16 single-clone tumors is reported with a
second clonality (9 within 0.05 of the true one, e.g. 0.425 + 0.4 for 0.42; 7
elsewhere). In 4 of 9 two-clone tumors the subclone is missed. One pair (TN17)
gets genome-wide false LOH at clonality 0.1. Tumor-only: every male tumor gets
false whole-chrX/chrY calls, and purities 0.8-0.85 come out as 0.775. See the
pull request that added this file for the suspected causes.
