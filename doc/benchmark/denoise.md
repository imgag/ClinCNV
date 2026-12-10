# `--denoise` for tumors: benchmark on simulated cohorts (2026-12-10)

Question: can the germline `--denoise` (robust PCA) remove systematic noise from tumors without removing or shrinking CNAs, including very large and recurrent ones? Short answer: robust PCA can not, a high-pass version can. The high-pass version is now what `--denoise` does in tumor-normal and tumor-only mode (see [somatic manual](../somatic_CNA_analysis.md#denoising---denoise)).

## Cohorts

All from `helper_scripts/simulate_cohorts.py`, 25 tumors each (30,000 targets, no off-targets), every cohort twice with the same seed: noise-free and noisy. The noisy version has 3 per-target noise profiles (sd 0.1 on the log scale) with a random weight per sample (tumors and normals) plus one profile shared by all tumors (`--somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1`); this roughly doubles the noise of the log ratios. Besides the usual 10-30 long CNAs, 2 homozygous deletions and 2 amplifications per tumor:

| cohort | seed | large CNAs per tumor |
|---|---|---|
| tumor-normal "realistic" | 5 | 3 random arm/chromosome CNAs, 4 recurrent arm/chromosome CNAs at 50% |
| tumor-normal "hard" | 7 | 3 random arm/chromosome CNAs, 4 recurrent arm/chromosome CNAs and 4 recurrent focal CNAs (12 targets, 7/1 and 0/0), each in 80% of tumors |
| tumor-only | 5 | as "realistic"; background: 25 normals, or the 25 tumors themselves |

Arm and chromosome events cover 10-25% of the genome per tumor, on top of the long CNAs.

```
python3 helper_scripts/simulate_cohorts.py --out sim_noisy --n 25 --seed 5 --cohorts tumor_normal --offtarget-bin 0 \
  --arm-cnas 3 --recurrent-arms 4 --recurrent-freq 0.5 --somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1
# noise-free: the same without the last three options; hard: --seed 7 --recurrent-focal 4 --recurrent-freq 0.8
# tumor-only: --cohorts tumor_only (simulated alone, so that both versions have the same CNAs)
```

## Signal kept, before calling

`helper_scripts/denoise_matrix_check.R` normalises the coverage like ClinCNV and compares, for each true CNA, the median log2 ratio after denoising with the same value in the noise-free cohort ("kept" = median ratio, 1 = untouched). Noise = median per-sample Qn of the log2 ratio outside CNAs.

Tumor-normal, hard cohort:

| | noise | arm | chromosome | recurrent arm/chr | recurrent focal | long | focal |
|---|---|---|---|---|---|---|---|
| noise-free | 0.189 | 1 | 1 | 1 | 1 | 1 | 1 |
| noisy, no denoising | 0.371 | 0.99 | 0.98 | 1.00 | 0.97 | 1.01 | 0.99 |
| noisy, robust PCA k=1 (germline `--denoise 1`) | 0.209 | 0.96 | 0.95 | **0.28** | **0.68** | 0.96 | 0.98 |
| noisy, robust PCA k=2 | 0.000 | 0.32 | 0.24 | 0 | 0.26 | 0.14 | 0.78 |
| noise-free, robust PCA k=1 | 0.184 | 0.98 | 0.99 | **0.33** | 0.82 | 0.98 | 0.99 |
| noisy, high-pass (new `--denoise`) | 0.204 | 1.00 | 0.98 | 0.99 | 0.95 | 1.00 | 0.99 |
| noise-free, high-pass | 0.186 | 1 | 1 | 1 | 1 | 1 | 1 |

Robust PCA treats a CNA shared by many tumors as low rank and removes most of it (88% of recurrent arm CNAs lost more than half of their log ratio with k=1), even on noise-free data; with k >= 2 it removes nearly all large CNAs. With a normal background (tumor-normal "realistic", tumor-only) the picture is the same: robust PCA k=1 keeps 53-61% of recurrent arm CNAs, the high-pass version 99-100%. With a tumor background (tumor-only, no normals) the high-pass version keeps 96-97% of arm, chromosome and long CNAs (robust PCA k=1: 91-94%, recurrent 79%).

Without the masking of short runs, the high-pass version kept only 81% of the recurrent focal CNAs: in 80% of tumors and in no normal, they ride on the component that the tumors share. With masking: 95%.

The number of components is chosen from the singular values of the high-pass residual (threshold 1.2 x the largest singular value of pure noise). It found 4 in every noisy cohort (3 noise profiles + the tumor profile; 3 with a tumor background, where the tumor profile is part of the cohort median) and 0 or 1 in the noise-free cohorts. The 1 is real: the noise of the cohort median that every tumor is divided by.

## Full ClinCNV runs

Tumor-normal and tumor-only with `--noPlot`, current defaults, with and without `--denoise 1`. "Wrong baseline": tumors with target precision < 0.7, a 1/0 level taken as the diploid baseline (independent of denoising: as many in the noise-free runs; caused by the BAF arm filter bug fixed afterwards, see [baseline_arms.md](baseline_arms.md), which also has these cohorts after the fix). Event recall: >= 50% of the CNA's targets called; CN ok: total copy number right among detected.

Tumor-normal:

| run | wrong baseline | target sens. | target prec. | arm recall / CN ok | chromosome recall / CN ok | recurrent recall / CN ok | recurrent_focal recall / CN ok | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|---|---|---|---|
| realistic, noise-free | 3/25 | 0.985 | 0.720 | 0.972 / 0.914 | 1.000 / 0.831 | 1.000 / 0.881 | - | 0.944 / 0.878 | 0.960 / 0.958 |
| realistic, noise-free, denoise | 3/25 | 0.985 | 0.721 | 0.972 / 0.914 | 1.000 / 0.831 | 1.000 / 0.881 | - | 0.942 / 0.874 | 0.950 / 0.979 |
| realistic, noisy | 2/25 | 0.953 | 0.791 | 0.944 / 0.971 | 0.988 / 0.841 | 1.000 / 0.864 | - | 0.838 / 0.909 | 0.880 / 0.943 |
| realistic, noisy, denoise | 2/25 | 0.978 | 0.794 | 0.972 / 0.914 | 0.988 / 0.841 | 1.000 / 0.814 | - | 0.926 / 0.903 | 0.960 / 0.948 |
| hard, noise-free | 7/25 | 0.982 | 0.610 | 0.976 / 0.854 | 1.000 / 0.667 | 1.000 / 0.676 | 0.911 / 0.972 | 0.922 / 0.770 | 0.970 / 0.959 |
| hard, noise-free, denoise | 7/25 | 0.982 | 0.610 | 0.976 / 0.854 | 1.000 / 0.667 | 1.000 / 0.676 | 0.899 / 0.986 | 0.924 / 0.768 | 0.970 / 0.979 |
| hard, noisy | 6/25 | 0.960 | 0.642 | 0.976 / 0.854 | 0.989 / 0.674 | 1.000 / 0.714 | 0.709 / 0.946 | 0.827 / 0.746 | 0.830 / 0.904 |
| hard, noisy, denoise | 7/25 | 0.977 | 0.612 | 0.976 / 0.805 | 1.000 / 0.690 | 1.000 / 0.667 | 0.873 / 0.870 | 0.897 / 0.722 | 0.910 / 0.912 |

Tumor-only (event clonality is the called `Purity`):

| run | wrong baseline | target sens. | target prec. | arm recall / CN ok | chromosome recall / CN ok | recurrent recall / CN ok | recurrent_focal recall / CN ok | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|---|---|---|---|
| normal background, noise-free | 0/25 | 0.982 | 0.985 | 1.000 / 0.976 | 0.987 / 1.000 | 1.000 / 0.780 | - | 0.933 / 0.953 | 0.980 / 0.959 |
| normal background, noise-free, denoise | 0/25 | 0.982 | 0.985 | 1.000 / 0.976 | 0.987 / 1.000 | 1.000 / 0.780 | - | 0.933 / 0.953 | 0.980 / 0.959 |
| normal background, noisy | 1/25 | 0.964 | 0.962 | 1.000 / 0.976 | 0.987 / 0.986 | 0.980 / 0.857 | - | 0.863 / 0.933 | 0.910 / 0.945 |
| normal background, noisy, denoise | 0/25 | 0.981 | 0.986 | 1.000 / 0.929 | 0.987 / 0.959 | 1.000 / 0.800 | - | 0.929 / 0.959 | 0.980 / 0.959 |
| tumor background, noisy | 2/25 | 0.962 | 0.886 | 1.000 / 0.833 | 0.987 / 0.851 | 0.980 / 0.306 | - | 0.859 / 0.915 | 0.910 / 0.945 |
| tumor background, noisy, denoise | 2/25 | 0.981 | 0.878 | 1.000 / 0.929 | 0.987 / 0.797 | 1.000 / 0.380 | - | 0.923 / 0.899 | 1.000 / 0.950 |

Right clone structure (number of clones and each within 0.05), tumor-normal: realistic 21/25 noise-free, 21/25 with denoising, 18/25 noisy, 17/25 noisy with denoising; hard 16, 16, 15, 15. Main clone purity: median error 0.006-0.007 in every run; more than 0.1 off: realistic 2, 2, 2, 1; hard 5, 5, 6, 5.

## Summary

* Denoising does not remove or shrink CNAs, also not whole chromosomes or CNAs present in 80% of the tumors: signal kept 95-100%, and on noise-free cohorts the calls are practically unchanged.
* On noisy cohorts it recovers most of what the noise cost: tumor-normal recall of long CNAs 0.838 -> 0.926 (noise-free 0.944), focal 0.88 -> 0.96 (0.96), recurrent focal (hard) 0.71 -> 0.87 (0.91); tumor-only long 0.863 -> 0.929 (0.933), focal 0.91 -> 0.98 (0.98), precision 0.962 -> 0.986 (0.985).
* It does not improve clone structures, and copy numbers of detected CNAs are not more often right. The changes are mostly n/1 in a clone against (n+1)/1 in a smaller clone, which give nearly the same coverage and BAF (see the `--penaltyUnusualCN` notes) and flip in both directions when the data change slightly; with denoising, a few clonal 2/1 recurrent CNAs went to 3/1 or 4/1 in a subclone (realistic recurrent CN ok 0.864 -> 0.814), and one hard tumor (TN10, 2/2 on chromosomes 1 and 12q) flipped to a 2/2 baseline. Recall improvements are robust; clonality differences are within what changes between any two slightly different inputs.
* Not covered: smooth genomic waves (they look like CNAs along the genome), off-target data (not denoised), chrX/chrY (not denoised), real data.

## Reproduce

```
Rscript helper_scripts/denoise_matrix_check.R sim_noisy sim_clean tumor_normal     # ~40 s
Rscript clinCNV.R --normal sim_noisy/tumor_normal/normal.cov --tumor sim_noisy/tumor_normal/tumor.cov \
  --pair sim_noisy/tumor_normal/pairs.txt --bafFolder sim_noisy/tumor_normal/bafs --bed sim_noisy/bed.bed \
  --out res_dn --hg38 --noPlot --denoise 1 --folderWithScript $PWD
python3 helper_scripts/compare_simulation.py --sim sim_noisy --mode tumor_normal --res res_dn
```
