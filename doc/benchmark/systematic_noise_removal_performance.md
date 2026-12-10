# Systematic noise removal (`--denoise`) in tumors: performance on simulated cohorts

*Updated 2026-12-10, current master (after the baseline fix in [baseline_arms.md](baseline_arms.md)).*

**Question.** Can systematic noise be removed from tumor coverage without removing or shrinking CNAs, including whole chromosomes and CNAs that are recurrent in the cohort? **Answer:** not with the germline robust PCA, but with the high-pass version that `--denoise` uses in tumor-normal and tumor-only mode (how it works: [somatic manual](../somatic_CNA_analysis.md#denoising---denoise)).

**Summary.**
* The CNA-safe denoising keeps 95-100% of the log-ratio signal of every class of CNA, also whole chromosomes and CNAs in 80% of the tumors, and brings the noise back to the noise-free level. Robust PCA (germline `--denoise 1`) keeps 28-61% of recurrent arm CNAs, even on noise-free data; with `--denoise 2` it removes nearly all large CNAs.
* In full runs on noisy cohorts it recovers most of the CNAs that the noise hid: on the 40-pair benchmark cohort, target sensitivity 0.924 -> 0.975 (noise-free 0.983), focal CNAs 0.84 -> 0.99. Precision is unchanged.
* Clone structures and copy numbers do not get better with denoising; they change in a few tumors in both directions (n/1 in a clone vs. (n+1)/1 in a smaller clone). On noise-free cohorts it removes 0 or 1 component (the noise of the cohort median); the calls stay practically the same, but the clone structure changed in a few tumors (+2, -3, 0 out of 25/25/40). Use `--denoise` when the data are noisy, not by default.
* Not covered: smooth genomic waves (they look like CNAs along the genome), off-target data and chrX/chrY (not denoised), real data.

## Cohorts

All from `helper_scripts/simulate_cohorts.py`, each simulated twice with the same seed: noise-free and noisy (`--somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1`: three per-target noise profiles with a random weight per sample, tumors and normals, plus one profile shared by all tumors; this roughly doubles the noise of the log ratios). Off-targets off.

| cohort | pairs | seed | CNAs per tumor |
|---|---|---|---|
| benchmark (`sim40`, as in [README.md](README.md)) | 40 | 2 | 10-30 long CNAs (2-20 Mb), 2 homozygous deletions, 2 amplifications, up to 3 clones; 60,000 targets |
| realistic | 25 | 5 | as above (2 clones, 30,000 targets) plus 3 random arm/chromosome CNAs and 4 recurrent arm/chromosome CNAs at 50% |
| hard | 25 | 7 | as realistic, but the 4 recurrent arm/chromosome CNAs and 4 recurrent focal CNAs (12 targets, 7/1 and 0/0) each in 80% of the tumors |
| tumor-only | 25 + 25 normals | 5 | as realistic; background: the normals, or the 25 tumors themselves |

In the realistic and hard cohorts the arm and chromosome events cover 10-25% of each tumor's genome, on top of the long CNAs.

```
python3 helper_scripts/simulate_cohorts.py --out sim40n --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2 \
  --offtarget-bin 0 --somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1      # noise-free: without the last 3 options
python3 helper_scripts/simulate_cohorts.py --out sim_noisy --n 25 --seed 5 --cohorts tumor_normal --offtarget-bin 0 \
  --arm-cnas 3 --recurrent-arms 4 --recurrent-freq 0.5 --somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1
# hard: --seed 7 --recurrent-focal 4 --recurrent-freq 0.8; tumor-only: --cohorts tumor_only (simulated alone, so both versions share the CNAs)
```

## Genome-wide view

The hard cohort, tumor TN13 (10 recurrent arm/chromosome and focal CNAs). Grey: log2 tumor/normal ratio per target, blue: the expected value of the true CNAs. The noise doubles the scatter; robust PCA removes it but also flattens the recurrent CNAs (chr2q gain, chr11 and chr13 losses: grey points at 0 under a blue step); the CNA-safe denoising removes the noise and leaves every CNA where it was.

![hard TN13 genome](noise/hard_genome_TN13_T.png)

All 25 tumors of the hard cohort in 2 Mb bins. Second panel: what the CNA-safe denoising removed (noisy minus denoised). It is target-level noise without any CNA structure; the denoised panel looks like the noise-free one.

![hard heatmap](noise/hard_heatmap.png)

Per CNA, median log2 ratio after denoising against the noise-free value (all 899 somatic CNAs of the hard cohort). Robust PCA pulls the recurrent CNAs (orange) towards 0; the CNA-safe version keeps them on the diagonal.

![hard signal](noise/hard_signal.png)

![hard noise](noise/hard_noise.png)

The benchmark cohort (`sim40`, CNAs at random, no recurrent ones), tumor TN07:

![sim40 TN07 genome](noise/sim40_genome_TN07_T.png)

![sim40 noise](noise/sim40_noise.png)

![sim40 signal](noise/sim40_signal.png)

Tumor-only with a tumor background (no normals, the 25 tumors are their own background), tumor TO13. The recurrent chr9 gain is partly absorbed by the background median in every version (the reason a tumor background should not be used with frequent recurrent CNAs, see the [somatic manual](../somatic_CNA_analysis.md#tumor-only-calling)); germline CNVs of the tumor are not part of the blue line.

![tumor background TO13 genome](noise/tumor_background_genome_TO13_T.png)

![tumor background heatmap](noise/tumor_background_heatmap.png)

![tumor background signal](noise/tumor_background_signal.png)

## Signal kept, before calling

`helper_scripts/denoise_matrix_check.R` normalises the coverage like ClinCNV and compares, for each true CNA, the median log2 ratio after denoising with the same value in the noise-free cohort ("kept" = median ratio, 1 = untouched; in brackets: fraction of CNAs that moved by more than half of their value). Noise = median per-sample Qn of the log2 ratio outside CNAs.

Hard cohort (tumor-normal):

| | noise | arm | chromosome | recurrent arm/chr | recurrent focal | long | focal |
|---|---|---|---|---|---|---|---|
| noise-free | 0.189 | 1 | 1 | 1 | 1 | 1 | 1 |
| noisy, no denoising | 0.371 | 0.99 | 0.98 | 1.00 | 0.97 | 1.01 | 0.99 |
| noisy, robust PCA k=1 | 0.209 | 0.95 | 0.95 | **0.28** (89%) | **0.68** (14%) | 0.96 | 0.98 |
| noisy, robust PCA k=2 | 0.000 | 0.32 | 0.24 | 0 (100%) | 0.26 | 0.13 | 0.78 |
| noise-free, robust PCA k=1 | 0.184 | 0.98 | 0.99 | **0.33** (80%) | 0.82 | 0.98 | 0.99 |
| noisy, CNA-safe | 0.204 | 1.00 | 0.98 | 0.99 (0%) | 0.95 (0%) | 1.00 | 0.99 |
| noise-free, CNA-safe | 0.186 | 1 | 1 | 1 | 1 | 1 | 1 |

Other cohorts, recurrent arm/chromosome CNAs and noise:

| cohort | noise noisy -> CNA-safe (noise-free) | recurrent kept: robust PCA k=1 / CNA-safe | long CNAs kept: robust PCA k=1 / CNA-safe |
|---|---|---|---|
| benchmark `sim40` (no recurrent CNAs) | 0.416 -> 0.208 (0.199) | - | 0.98 / 1.00 |
| realistic | 0.420 -> 0.200 (0.200) | 0.53 / 1.00 | 0.94 / 0.99 |
| tumor-only, normal background | 0.327 -> 0.155 (0.144) | 0.61 / 0.99 | 0.95 / 0.99 |
| tumor-only, tumor background | 0.269 -> 0.162 (0.143) | 0.79 / 1.06 | 0.92 / 0.96 |

With a tumor background the CNA-safe version keeps 96-97% of arm, chromosome and long CNAs (recurrent: 1.06 also without denoising, the background median shift).

Without the masking of short runs, the high-pass version kept only 81% of the recurrent focal CNAs: present in 80% of tumors and no normal, they ride on the component that the tumors share. The number of components is chosen from the singular values of the high-pass residual (1.2 x the largest singular value of pure noise): 4 in every noisy cohort (3 noise profiles + the tumor profile; 3 with a tumor background, where the tumor profile is part of the cohort median), 0 or 1 in the noise-free ones. The 1 is real: the noise of the cohort median that every tumor is divided by.

## Full ClinCNV runs

Current defaults, `--noPlot`, with and without `--denoise 1`. Event recall: >= 50% of the CNA's targets called; CN ok: total copy number right among detected; wrong baseline: target precision < 0.7. Right clone structure: number of clones right and each within 0.05.

### Tumor-normal, benchmark cohort (40 pairs)

| run | wrong baseline | target sens. | target prec. | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|
| noise-free | 0/40 | 0.983 | 0.991 | 0.985 / 0.976 | 0.981 / 0.962 |
| noise-free, denoise | 0/40 | 0.983 | 0.991 | 0.984 / 0.974 | 0.981 / 0.968 |
| noisy | 0/40 | 0.924 | 0.985 | 0.905 / 0.968 | 0.844 / 0.963 |
| noisy, denoise | 0/40 | 0.975 | 0.986 | 0.975 / 0.954 | 0.988 / 0.962 |

Right clone structure: 32, 32, 30, 31 of 40.

### Tumor-normal, aneuploid cohorts (25 pairs each)

| run | wrong baseline | target sens. | target prec. | arm recall / CN ok | chromosome recall / CN ok | recurrent recall / CN ok | recurrent_focal recall / CN ok | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|---|---|---|---|
| realistic, noise-free | 0/25 | 0.983 | 0.996 | 0.972 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | - | 0.937 / 0.974 | 0.990 / 0.929 |
| realistic, noise-free, denoise | 0/25 | 0.982 | 0.996 | 0.972 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | - | 0.933 / 0.978 | 0.980 / 0.929 |
| realistic, noisy | 0/25 | 0.949 | 0.988 | 0.944 / 1.000 | 0.988 / 0.963 | 1.000 / 0.966 | - | 0.825 / 0.959 | 0.880 / 0.932 |
| realistic, noisy, denoise | 0/25 | 0.978 | 0.989 | 0.972 / 0.971 | 0.988 / 0.988 | 1.000 / 0.949 | - | 0.922 / 0.954 | 0.980 / 0.959 |
| hard, noise-free | 0/25 | 0.984 | 0.996 | 0.976 / 1.000 | 1.000 / 1.000 | 1.000 / 0.990 | 0.987 / 0.974 | 0.907 / 0.968 | 0.990 / 0.970 |
| hard, noise-free, denoise | 0/25 | 0.984 | 0.994 | 0.976 / 1.000 | 1.000 / 1.000 | 1.000 / 0.990 | 1.000 / 0.949 | 0.909 / 0.959 | 0.990 / 0.990 |
| hard, noisy | 0/25 | 0.958 | 0.991 | 0.976 / 0.976 | 0.989 / 0.965 | 1.000 / 0.981 | 0.722 / 0.947 | 0.792 / 0.935 | 0.840 / 0.952 |
| hard, noisy, denoise | 0/25 | 0.978 | 0.993 | 0.976 / 0.976 | 1.000 / 0.977 | 1.000 / 0.981 | 0.949 / 0.880 | 0.885 / 0.940 | 0.980 / 0.929 |

Right clone structure: realistic 21, 23, 17, 18; hard 20, 17, 19, 19 (same order as the rows).

### Tumor-only (25 tumors)

| run | wrong baseline | target sens. | target prec. | arm recall / CN ok | chromosome recall / CN ok | recurrent recall / CN ok | recurrent_focal recall / CN ok | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|---|---|---|---|
| normal background, noise-free | 0/25 | 0.982 | 0.985 | 1.000 / 0.976 | 0.987 / 1.000 | 1.000 / 0.780 | - | 0.933 / 0.953 | 0.980 / 0.959 |
| normal background, noise-free, denoise | 0/25 | 0.982 | 0.985 | 1.000 / 0.976 | 0.987 / 1.000 | 1.000 / 0.780 | - | 0.933 / 0.953 | 0.980 / 0.959 |
| normal background, noisy | 1/25 | 0.964 | 0.962 | 1.000 / 0.976 | 0.987 / 0.986 | 0.980 / 0.857 | - | 0.863 / 0.933 | 0.910 / 0.945 |
| normal background, noisy, denoise | 0/25 | 0.981 | 0.986 | 1.000 / 0.929 | 0.987 / 0.959 | 1.000 / 0.800 | - | 0.929 / 0.959 | 0.980 / 0.959 |
| tumor background, noisy | 2/25 | 0.962 | 0.886 | 1.000 / 0.833 | 0.987 / 0.851 | 0.980 / 0.306 | - | 0.859 / 0.915 | 0.910 / 0.945 |
| tumor background, noisy, denoise | 2/25 | 0.981 | 0.878 | 1.000 / 0.929 | 0.987 / 0.797 | 1.000 / 0.380 | - | 0.923 / 0.899 | 1.000 / 0.950 |

Tumor-only is not affected by the baseline fix. With a normal background and no noise, `--denoise` found no noise component and the output is identical.

## What denoising does not fix

* Clone structures and copy numbers of detected CNAs. The changes are mostly n/1 in a clone against (n+1)/1 in a smaller clone, which give nearly the same coverage and BAF and flip in both directions when the input changes slightly (see the `--penaltyUnusualCN` notes in [README.md](README.md)). In the hard cohort the recurrent focal CNAs are found much more often with denoising (0.72 -> 0.95) but their copy number is right less often (0.95 -> 0.88).
* On noise-free data the one component it finds (the noise of the cohort median) is real but small; removing it changed the clone structure of 2-3 tumors per cohort in either direction. A higher threshold for the number of components would avoid that; not changed here.
* Smooth genomic waves, off-target data, chrX/chrY, real data.

## Reproduce

```
Rscript helper_scripts/denoise_matrix_check.R sim_noisy sim_clean tumor_normal dump/realistic   # ~40 s, tables above
python3 helper_scripts/denoise_plots.py --dump dump/realistic --label realistic --out plots --samples TN01_T
Rscript clinCNV.R --normal sim_noisy/tumor_normal/normal.cov --tumor sim_noisy/tumor_normal/tumor.cov \
  --pair sim_noisy/tumor_normal/pairs.txt --bafFolder sim_noisy/tumor_normal/bafs --bed sim_noisy/bed.bed \
  --out res_dn --hg38 --noPlot --denoise 1 --folderWithScript $PWD
python3 helper_scripts/compare_simulation.py --sim sim_noisy --mode tumor_normal --res res_dn
```
