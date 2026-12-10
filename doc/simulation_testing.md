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

* **off-targets** (tumor-normal and tumor-only only, not germline): the genome
  (centromere bands skipped) is tiled into 100 kb bins (`--offtarget-bin`,
  0 = none). Reads per bin ~ `Poisson(lambda * eff * g * CN / 2)` with
  `lambda = depth * bin / 150`, a per-bin efficiency `eff ~ Gamma(5, 1/5)`
  shared by all samples and per-sample noise `g ~ Gamma(10, 1/10)`; the file holds
  the mean depth (as `BedCoverage` writes it), on average 0.05x
  (`--offtarget-depth`, per sample x U(0.6, 1.4)). A bin gets the copy number of
  the nearest target. Off-targets use their own random stream, so the on-target
  coverage and the BAFs are the same with or without them. Files:
  `offtarget.bed`, `tumor_normal/{normal,tumor}_offtarget.cov`,
  `tumor_only/normal_offtarget.cov`.

## Running

```
python3 helper_scripts/simulate_cohorts.py --out sim --n 25 --seed 1    # ~3 s

Rscript clinCNV.R --normal sim/germline/normal.cov --bed sim/bed.bed --out res_gl --hg38 --folderWithScript $PWD
Rscript clinCNV.R --normal sim/tumor_normal/normal.cov --tumor sim/tumor_normal/tumor.cov \
  --pair sim/tumor_normal/pairs.txt --bafFolder sim/tumor_normal/bafs --bed sim/bed.bed --out res_tn --hg38 --folderWithScript $PWD
Rscript clinCNV.R --normal sim/tumor_only/normal.cov --onlyTumor --bafFolder sim/tumor_only/bafs \
  --bed sim/bed.bed --out res_to --hg38 --folderWithScript $PWD

# with off-targets
Rscript clinCNV.R --normal sim/tumor_normal/normal.cov --tumor sim/tumor_normal/tumor.cov \
  --pair sim/tumor_normal/pairs.txt --bafFolder sim/tumor_normal/bafs --bed sim/bed.bed \
  --normalOfftarget sim/tumor_normal/normal_offtarget.cov --tumorOfftarget sim/tumor_normal/tumor_offtarget.cov \
  --bedOfftarget sim/offtarget.bed --out res_tn_off --hg38 --folderWithScript $PWD
Rscript clinCNV.R --normal sim/tumor_only/normal.cov --onlyTumor --bafFolder sim/tumor_only/bafs \
  --normalOfftarget sim/tumor_only/normal_offtarget.cov --bedOfftarget sim/offtarget.bed \
  --bed sim/bed.bed --out res_to_off --hg38 --folderWithScript $PWD

python3 helper_scripts/compare_simulation.py --sim sim --mode germline     --res res_gl
python3 helper_scripts/compare_simulation.py --sim sim --mode tumor_normal --res res_tn
python3 helper_scripts/compare_simulation.py --sim sim --mode tumor_only   --res res_to
```

`tumor_only/normal.cov` holds 25 background normals and the 25 tumors together,
as `--onlyTumor` expects. The tumor-normal run takes ~15 s per pair (~2 min before the
somatic speedup, 2026-12-09) plus ~5 s per pair of BAF preprocessing; it can be
split by running several processes with subsets of `pairs.txt` (use a separate
copy of the BAF folder per process, ClinCNV writes into it).

## Large CNAs and systematic noise in somatic cohorts

For testing `--denoise` (see [benchmark/systematic_noise_removal_performance.md](benchmark/systematic_noise_removal_performance.md)):

* `--arm-cnas N`: N extra CNAs per tumor covering a whole arm (50%) or a whole chromosome (1/0, 2/1, 2/0, 2/2, 3/1; 30% of them in a random clone, the rest clonal).
* `--recurrent-arms K`, `--recurrent-focal K`, `--recurrent-freq F`: K arm/chromosome CNAs (alternating 2/1 and 1/0) and K focal CNAs of 12 targets (alternating 7/1 and 0/0), each fixed for the cohort and carried by a tumor with probability F (clonal).
* Targets of germline CNVs are left out of these events, so an event is written as runs of targets. `truth_large_events.tsv` lists them with their kind (arm, chromosome, recurrent, recurrent_focal); they are also in `truth_cnvs.tsv`.
* `--somatic-noise-factors K`, `--somatic-noise-sd S`: K per-target log-efficiency profiles (sd S), every sample (tumors and normals) gets its own N(0,1) weight per profile, written to `noise_weights.tsv`. `--tumor-batch-sd S`: one more profile shared by all tumors.

All of these use their own random streams, so without them a cohort is unchanged. The noise options change only the coverage, not the CNAs, so a noisy and a noise-free cohort with the same seed have the same truth when the somatic cohort is simulated alone (`--cohorts tumor_normal` or `--cohorts tumor_only`). `helper_scripts/denoise_matrix_check.R` compares the CNA signal kept by both `--denoise` procedures on such a pair without running ClinCNV.

## Results on seed 1 (2026-12-09, 29,099 targets)

These numbers were measured before the BAF likelihood fix for balanced states and the retuned somatic defaults of version 2.0.0. With those, tumor-normal target precision on the same cohort is 0.993 (see the off-target section of [benchmark/findings.md](benchmark/findings.md)); the current tumor-normal benchmark is in [benchmark](benchmark/README.md).

| cohort | events found | CN correct | target precision | clonality MAE |
|---|---|---|---|---|
| germline (25) | 89/89 | 100% | 1.000 | - |
| tumor-normal (25 pairs) | 577/595 | 97% | 0.786 | 0.018 |
| tumor-only (25 + 25 background) | 676/726 | 95% | 0.995 | 0.042 |

Tumor-normal purity/clonality: the main clone is within 0.025 of the truth in
25/25 tumors, and all 16 single-clone tumors are reported with exactly one
clone. In 4 of 9 two-clone tumors the subclone is missed or misplaced
(e.g. 0.484 called as 0.25). One pair (TN17, clones 0.457 and 0.204) still gets
whole-arm LOH at clonality 0.1 on most arms (precision 0.155); this is open.

Tumor-only: purities 0.80-0.83 are now reported as 0.8-0.825, and male chrX/chrY
are no longer called. Subclones below ~0.26 are often missed.

Before the fixes in the pull request after #4 (min. 2 clones, male BAF baseline,
homdels capped at purity 0.775, ...) the numbers were: tumor-normal CN correct
94%, clonality MAE 0.039, every single-clone tumor with a spurious second
clone; tumor-only precision 0.698.

## Whole genome duplication

`--wgd-tumors K` makes the first K tumors of each somatic cohort tetraploid without any diploid region: tumor cells are 2/2 outside CNAs (chrX/Y doubled too). A fraction `--wgd-pre-fraction` (default 0.3) of the long CNAs happened before the doubling and is clonal (2/0, 4/0, 4/2); the others change one copy of the 2/2 genome (2/1, 3/2, 3/1, 4/2; never 1/1, which would be a diploid anchor) and can sit in a subclone. Homozygous deletions and amplifications are added as for the other tumors. `--somatic-snvs N` writes N somatic SNVs per tumor to `bafs/<tumor>_somatic.tsv`: 60% clonal, of which, in a WGD tumor, `--wgd-pre-snv` (default 0.5) arose before the doubling (on 2 copies of a 2/2 region), the rest subclonal. WGD tumors and somatic SNVs use their own random streams, so the rest of the cohort is the same as without these options. `truth_samples.tsv` has a `wgd` column.

```
python3 helper_scripts/simulate_cohorts.py --out wsim  --n 8 --seed 3 --cohorts tumor_normal,tumor_only --wgd-tumors 3 --somatic-snvs 300
python3 helper_scripts/simulate_cohorts.py --out wsim0 --n 8 --seed 4 --cohorts tumor_normal,tumor_only --wgd-tumors 3 --wgd-pre-fraction 0 --somatic-snvs 300

# default run of all pairs, then the WGD tumors again with --WGD
Rscript clinCNV.R --normal wsim/tumor_normal/normal.cov --tumor wsim/tumor_normal/tumor.cov --pair wsim/tumor_normal/pairs.txt \
  --bafFolder wsim/tumor_normal/bafs --bed wsim/bed.bed --out res_wsim --hg38 --folderWithScript $PWD
Rscript clinCNV.R ... --out res_wsim_wgd --normalSample TN01_N --tumorSample TN01_T --WGD      # and TN02, TN03
Rscript clinCNV.R --normal wsim/tumor_only/normal.cov --onlyTumor --bafFolder wsim/tumor_only/bafs \
  --bed wsim/bed.bed --out res_wsim_to --hg38 --folderWithScript $PWD
Rscript clinCNV.R ... --out res_wsim_to_wgd --tumorSample TO01_T --WGD                           # and TO02, TO03
```

Results (2026-12-10, 29,099 targets; tumor-normal 2.5 min for 8 pairs in 2 processes). Without `--WGD` the calls of all 8 `wsim` pairs are identical to the previous version. On the three WGD tumors of each cohort, chrX/chrY left out:

| cohort, WGD tumors | run | target precision | CN correct among found CNAs | clonality MAE | main purity (truth) |
|---|---|---|---|---|---|
| wsim tumor-normal | default | 0.915 | 15% | 0.232 | 0.7, 0.925, 0.875 (0.533, 0.878, 0.789) |
| | `--WGD` | 0.962 | 91% | 0.071 | 0.55, 0.875, 0.775 |
| wsim0 tumor-normal (no pre-WGD CNAs) | default | 0.963 | 31% | 0.223 | 0.875, 0.825, 0.7 (0.793, 0.716, 0.539) |
| | `--WGD` | 0.947 | 77% | 0.136 | 0.8, 0.725, 0.55 |
| wsim tumor-only (all chromosomes) | default | 0.980 | 13% | 0.251 | |
| | `--WGD` | 0.992 | 69% | 0.223 | |

Without `--WGD` a WGD tumor of purity p is fitted with a main clone at 2p/(1+p) and a second clone at about half of it (above: 0.7 and 0.325 for p = 0.533). With `--WGD` the main purity is right, subclone fractions are less accurate (wsim0 TN01: 0.268 for a true 0.509) and spurious subclones appear. On male chrX `--WGD` made more false calls (8 instead of 2 in wsim0 TN01).

A report with plots of the three `wsim` tumor-normal WGD tumors is in [wgd_example](wgd_example/README.md) (`helper_scripts/wgd_report.py`).

SNV score (`##WGD evidence` line) of the default runs, 300 simulated somatic SNVs per tumor:

| | WGD tumors | diploid tumors |
|---|---|---|
| wsim tumor-normal | 47, 85, 81 | 1.2, 0.5, 2.0, 8.9, 5.8 |
| wsim0 tumor-normal | 27, 64, 0.5 | 1.2, 0.7, 0.2, 0, 0.3 |
| wsim tumor-only | 90, 84, 49 | 0, 0, 0, 10.0, 0 |

With the threshold of 20, 8 of 9 WGD tumors and none of the 13 diploid tumors are flagged. The missed tumor (wsim0 TN03) got its second clone at 0.43 of the main clone, so it was modelled as a real subclone. The Bielski criterion, LOH fraction and ploidy did not flag any simulated tumor (the simulated WGD tumors have little LOH).

## Benchmark report

`helper_scripts/benchmark_report.py` writes a markdown report with plots for a
tumor-normal run: truth-vs-inferred purity and clonality, clone structure per
sample, and IGV-like whole-genome views of the worst samples. The current one
is in [`doc/benchmark/`](benchmark/README.md). It was made with:

```
python3 helper_scripts/simulate_cohorts.py --out sim40 --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2
Rscript clinCNV.R --normal sim40/tumor_normal/normal.cov --tumor sim40/tumor_normal/tumor.cov \
  --pair sim40/tumor_normal/pairs.txt --bafFolder sim40/tumor_normal/bafs --bed sim40/bed.bed --out res40 --hg38 --folderWithScript $PWD
python3 helper_scripts/benchmark_report.py --sim sim40 --res res40 --out doc/benchmark --notes doc/benchmark/findings.md \
  --baseline res40_earliest --baseline-label "earliest version" --label "current version" \
  --tumor-only "res40_to=tumor-only, normal background" --tumor-only "res40_tt=tumor-only, tumor background"
```

`res40_to` is the same 40 tumors in tumor-only mode, with the 40 normals as background:

```
mkdir -p sim40to/bafs
paste sim40/tumor_normal/normal.cov <(cut -f4- sim40/tumor_normal/tumor.cov) > sim40to/normal.cov
cp sim40/tumor_normal/bafs/*_T.tsv sim40to/bafs/
Rscript clinCNV.R --normal sim40to/normal.cov --onlyTumor --bafFolder sim40to/bafs \
  --bed sim40/bed.bed --out res40_to --hg38 --folderWithScript $PWD
```

`res40_tt` uses the tumors alone as their own background (`--normal sim40/tumor_normal/tumor.cov`,
same BAF folder, `--out res40_tt`).

`--baseline` adds a side-by-side table and plot for another ClinCNV version run on the
same data; `res40_earliest` is commit `27cb0dd` (the code when this repository was
created) with two R 4.x crash fixes, see `doc/benchmark/findings.md`. That version
takes ~12 min per pair, and the original skips a pair whose output folder already
exists, so delete half-finished folders before re-running.

The tumor-normal run takes ~5 min split over 4 processes (58k targets, 40 pairs) since the somatic speedup.

## Batch effects and clustering outliers

`--batches K` gives the germline cohort K batches, each with its own per-target efficiency
profile (lognormal, sd `--batch-sd`, default 0.15), so that the UMAP + HDBSCAN clustering
(`--minimumNumOfElemsInCluster`) has something to find. `--outliers M` adds M low-quality
samples, each made from one batch: `noisy` and `noisy_strong` (extra per-target noise, sd 0.15
and 0.3), `mixed` (60% own batch, 40% another), `lowdepth` (10-20x) and `wavy` (smooth genomic
waves). `germline/batches.tsv` holds each sample's true batch and outlier type. Without these
flags the germline cohort is unchanged.

```
python3 helper_scripts/simulate_cohorts.py --out bsim --cohorts germline --n 120 --batches 6 --outliers 24 --batch-sd 0.05 --seed 5
Rscript clinCNV.R --normal bsim/germline/normal.cov --bed bsim/bed.bed --out res_bsim --hg38 \
  --folderWithScript $PWD --minimumNumOfElemsInCluster 12        # no --noPlot: it skips clustering
```

Compare `res_bsim/clusterization_of_samples.tsv` with `bsim/germline/batches.tsv`. With
batch sd >= 0.05 HDBSCAN puts almost every sample, outliers included, into its own batch's
cluster; at 0.03 it leaves a third of the samples unclustered and sometimes merges batches,
and at 0.02 it finds no cluster (then everything is one cluster, which is right: such batch
effects are far below the Poisson noise). Outliers with strong genomic waves are the case
where the attachment rule matters: UMAP places them next to an arbitrary cluster.
