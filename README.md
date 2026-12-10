# ClinCNV 2.0.0

ClinCNV detects copy-number variants (CNVs) in germline samples and copy-number alterations (CNAs) in tumors from NGS data: gene panels, exomes and whole genomes. It works on cohorts: it learns the expected coverage and its variance from the samples you give it, so it needs at least 10 samples sequenced the same way, and around 40 is better.

Authors: G. Demidov, S. Ossowski. Version 2.0.0 was developed by German Demidov together with Claude (an AI model by Anthropic), see [What's new in 2.0.0](#whats-new-in-200) and [CHANGELOG.md](CHANGELOG.md).

Thanks to all the contributors of the 1.x releases!

If you use ClinCNV in a publication, please [cite it](#citing-clincnv).

This software is distributed under the [MIT licence](./LICENSE).

## Contents

- [What's new in 2.0.0](#whats-new-in-200)
- [What ClinCNV can do](#what-clincnv-can-do)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Input file formats](#input-file-formats)
- [Preparing the input files](#preparing-the-input-files)
- [Full list of parameters](#full-list-of-parameters)
- [Testing on simulated data](#testing-on-simulated-data)
- [Citing ClinCNV](#citing-clincnv)

Detailed manuals are in the [`doc`](doc) folder. Read them in this order: [install.md](doc/install.md), [preliminary_steps.md](doc/preliminary_steps.md) (with [baf_extraction.md](doc/baf_extraction.md) for somatic BAF files), and then the one for your analysis: [germline](doc/germline_CNV_analysis.md), [somatic](doc/somatic_CNA_analysis.md) (tumor-normal and tumor-only) or [trios](doc/trios_CNV_analysis.md).

## What's new in 2.0.0

2.0.0 is a maintenance and accuracy release of ClinCNV 1.x (the last upstream version was 1.20.0). The input files and the command line stay compatible, but some somatic defaults changed, so somatic results will differ from 1.x.

**Runs on current R, faster, in parallel**

- Works with R 4.x (tested with R 4.3). Several conditions that R 4.2 and later reject as errors are fixed, and input errors now end with exit status 1, so pipelines can detect a failed run.
- Germline calling is about 6 times faster on one thread (the 50-sample example from this README: 15 min before, 2.5 min now) and output is identical to 1.x.
- `--numberOfThreads N` now really parallelises: germline samples are called in parallel (one process per sample), and the heavy cohort-wide steps are spread over N workers. If parallel workers can not be started (Windows, no fork, resource limits) or a worker fails, ClinCNV prints a message and continues sequentially. Sequential and parallel runs give the same results.
- Somatic calling (tumor-normal and tumor-only) is about 10 times faster with identical output, mostly from vectorised BAF likelihoods, a faster clone search and C++ segment scoring. The C++ part needs the optional `Rcpp` package and a compiler; without them ClinCNV uses the R version.

**Somatic accuracy**

On 40 simulated tumor-normal pairs with up to 3 clones (see [doc/benchmark](doc/benchmark/README.md)), 2.0.0 versus the code as it was before these changes:

| | 1.x | 2.0.0 |
|---|---|---|
| target precision | 0.835 | 0.991 |
| copy number correct among found CNAs | 93.1% | 97.3% |
| purity, mean absolute error | 0.042 | 0.008 |
| single-clone tumors reported with one clone | 0 / 18 | 18 / 18 |
| samples with exactly the right clone structure | 10 / 40 | 32 / 40 |

The fixes behind these numbers:

- A tumor can now consist of a single clone. 1.x always reported at least two clones.
- Balanced copy-number states (for example 1/1 or 2/2) were penalised in the BAF likelihood, which produced false LOH and allelic imbalance at low clonality. Fixed.
- Clone purities of the second round of CNAs overwrote each other. Fixed.
- New `--minimumClone` (default 0.15): clones smaller than this cell fraction are removed from the model. `--minimumPurity` (default 20%) now applies to the main clone only. Both accept a fraction (`0.2`) or a percent (`20`).
- Clonal-structure defaults were retuned on simulated data: `--clonePenalty` 300 -> 100, `--penaltyHigherCopyOneSegment` 0.01 -> 0.003, `--clonalityForChecking` 0.4 -> 0.3.
- New `--penaltyUnusualCN` (default 100): a prior against states such as 3/2 or 3/3, which the model used to explain a missing middle clone. On 40 simulated pairs: 32 instead of 31 right clone structures, copy number correct 95.5% -> 96.3%, no such states called any more (14 before).
- Baseline arms: very aneuploid tumors (many BAF-clean arms) could get a loss as their diploid baseline, because the BAF filter on the baseline arms was dropped whenever 6 or more arms passed it. Fixed; on 40 simulated pairs copy number correct 96.3% -> 97.3% ([doc/benchmark/baseline_arms.md](doc/benchmark/baseline_arms.md)).
- The misspelled `--pnealtyHigherCopy` and `--pnealtyHigherCopyOneSegment` are now `--penaltyHigherCopy` and `--penaltyHigherCopyOneSegment`. The old names still work.
- Tumor-only: the expected BAF on male chrX and chrY is right now, so these chromosomes are no longer called as LOH; homozygous deletions in high-purity tumors (>= 0.8) are allowed when the sample has a BAF file.
- Off-target coverage: tumor-only and tumor-normal runs no longer crash with off-target data, and three off-target filters that used on-target data by mistake are fixed.

**Whole genome duplication**

- New `--WGD` for one tumor (`--tumorSample`, plus `--normalSample` in tumor-normal mode): the default state becomes 2/2, so a tetraploid tumor no longer needs a diploid region as anchor. On simulated tetraploid tumors the share of CNAs with the right copy number went from 13-31% to 69-91%.
- Every somatic output has a `##WGD evidence` header line: a score of 2/2 versus 1/1 baseline from the tumor's somatic SNVs (optional `<TumorID>_somatic.tsv` in the BAF folder, used for nothing else), the Bielski et al. 2018 criterion, the LOH fraction and the ploidy, and "whole genome duplication is suspected, try to rerun with WGD flag!" when the evidence is strong. See [Whole genome duplication](doc/somatic_CNA_analysis.md#whole-genome-duplication).

**Germline**

- `--superRecall` restarts from its given value for every sample. In 1.x a raised threshold carried over to all later samples.

**Testing**

- `helper_scripts/baf_extractor.py` reads VCFs of any common caller (GATK, Mutect2, DeepVariant, Strelka2, FreeBayes, VarScan2, bcftools, Platypus), writes the BAF files of a tumor-normal pair at the normal's heterozygous SNVs (tumor counts from a VCF or straight from the BAM), writes tumor-only BAF files at a panel of common SNPs, builds such panels from gnomAD, and writes an IGV track for every BAF file. See [doc/baf_extraction.md](doc/baf_extraction.md).
- `helper_scripts/simulate_cohorts.py` writes synthetic germline, tumor-normal and tumor-only cohorts with a known truth (coverage, off-target coverage, BAF files), `helper_scripts/compare_simulation.py` compares ClinCNV calls with the truth, and `helper_scripts/benchmark_report.py` writes a report with plots. See [doc/simulation_testing.md](doc/simulation_testing.md).
- Unused and unreachable code was removed.

## What ClinCNV can do

- **Germline CNVs** in panels, exomes and genomes, from on-target coverage and, optionally, off-target coverage. Polymorphic CNVs (`--polymorphicCalling`) and mosaic CNVs (`--mosaicism`) are separate modes.
- **Somatic CNAs in tumor-normal pairs**, from coverage and B-allele frequencies (BAF), with allele-specific copy numbers, LOH, purity and up to several subclones. A second round of CNAs inside an earlier one can be modelled.
- **Somatic CNAs in tumor-only samples** (`--onlyTumor`) against a background of normal samples or of other tumors, best with BAF files (measured at a panel of common SNPs) and off-target coverage.
- **Trios**: joint calling of a child and the parents (`--triosFile`), which gives consistent calls across the family.

Supported references are `hg19` (default) and `hg38` (**use `--hg38`**). For another diploid organism replace `cytobands.txt` with the cytobands of its genome.

Some practical limits:

- Analyse samples sequenced with the same enrichment kit and roughly the same depth together. 1x and 30x genomes, or two different panels, belong in separate runs.
- Very small panels (tens of genes) do not work. Panels with hundreds of regions work, but GC correction is less accurate for them.
- For somatic calling, use BAFs whenever you can: they make purity, clonality and LOH calls much more reliable. You only need to drop the samples' VCF or gVCF files into the `--bafFolder`: ClinCNV makes the BAF files itself ([how](doc/baf_extraction.md#vcfs-in-the-baf-folder)).

## Installation

ClinCNV is a set of R scripts and runs on Linux and macOS.

```
git clone https://github.com/GermanDemidov/ClinCNV_LLM.git
```

Install R 4.0 or newer (2.0.0 is tested with R 4.3) and these packages:

```
install.packages(c("optparse", "robustbase", "MASS", "data.table", "foreach", "doParallel",
                   "mclust", "R.utils", "RColorBrewer", "party", "dbscan", "umap"))
```

Optional, but recommended: `Rcpp` makes somatic calling and the likelihood computation several times faster. It needs a C++ compiler; if compiling fails, ClinCNV says so and falls back to the R code.

```
install.packages("Rcpp")
```

**Test run** (50 germline samples shipped in `samples/`, about 2.5 minutes on one thread):

```
fold=/folder/with/the/cloned/ClinCNV_LLM
mkdir $fold/results
Rscript $fold/clinCNV.R --bed $fold/samples/bed_file.bed --normal $fold/samples/coverages_normal.cov \
  --out $fold/results --folderWithScript $fold --numberOfThreads 4
```

Results appear in `$fold/results/normal/`, one folder per sample. Use **absolute** paths. If the run fails because it can not write, check the permissions of the output folder.

## Quick start

All analyses need a GC-annotated `.bed` file and a `.cov` coverage table, see [Input file formats](#input-file-formats).

Germline:

```
Rscript clinCNV.R --normal normal.cov --bed annotated.bed --out outputFolder --folderWithScript $PWD --numberOfThreads 4
```

Tumor-normal pairs, with BAFs and off-target coverage. **The simplest way to get BAFs: copy (or link) the VCF or gVCF files of your samples into one folder and give it as `--bafFolder`.** ClinCNV makes the BAF files from them itself, no extra step needed. Name each file after its sample as in the coverage tables, with any suffix after `.`, `_` or `-`:

```
/path/to/bafs/
    Normal1.vcf.gz                  # or Normal1_germline.vcf.gz, Normal1.g.vcf.gz, Normal1.gvcf, ...
    Tumor1.vcf.gz                   # the tumor VCF must report the normal's heterozygous sites (gVCF or joint calling)
```

(To make the BAF files yourself, for example with tumor counts straight from the BAM, see [Preparing the input files](#preparing-the-input-files).) Then

```
Rscript clinCNV.R --normal normal.cov --tumor tumor.cov --pair pairs.txt --bed annotated.bed \
  --normalOfftarget normal_off.cov --tumorOfftarget tumor_off.cov --bedOfftarget offtarget.bed \
  --bafFolder /path/to/bafs --out outputFolder --folderWithScript $PWD
```

Tumor-only (put the tumors and the background samples into the same `--normal` table). The background can be 20 or more normals, or just a cohort of tumors (20 or more) as long as their CNAs are not recurrent and frequent at the same positions: the robust estimators inside ClinCNV take care of the rest. Here too the tumor VCFs or gVCFs can simply go into the `--bafFolder` (`Tumor1.vcf.gz`, `Tumor1.g.vcf.gz`, ...), and ClinCNV makes the BAF files itself. Better BAFs come from a panel of common SNPs counted in the tumor BAM, because a VCF only has the sites the caller reported; build the panel once (see [Preparing the input files](#preparing-the-input-files)):

```
helper_scripts/build_snp_panels.sh panels    # hg19 and GRCh38, AF >= 0.01, ~10 min
python3 helper_scripts/baf_extractor.py tumor-only --panel panels/common_snps_af0.01_GRCh38.tsv.gz \
    --bed annotated.bed --tumor-bam Tumor1.bam --out /path/to/bafs/Tumor1.tsv
```

then

```
Rscript clinCNV.R --onlyTumor --normal normals_and_tumors.cov --bed annotated.bed \
  --normalOfftarget normals_and_tumors_off.cov --bedOfftarget offtarget.bed \
  --bafFolder /path/to/bafs --out outputFolder --folderWithScript $PWD
```

Add `--normalSample SAMPLE_ID` to call a single tumor; all others are still used as background.

Trios:

```
Rscript clinCNV.R --normal normal.cov --bed annotated.bed --triosFile trios.txt --out outputFolder --folderWithScript $PWD
```

Writing IGV tracks takes a noticeable part of the run time: `--visulizationIGV` skips them if you only need the calls. `--noPlot` skips the additional plots.

## Input file formats

ClinCNV uses up to three kinds of data: on-target coverage, off-target coverage and B-allele frequencies. Whole genomes have no off-target reads, and for shallow genomes only coverage is informative.

### Annotated .bed file

A `.bed` file annotated with GC content (fraction from 0 to 1, 4th column) and optionally with genes (5th column). Remove the header or comment it out with `#`.

```
chrI[char, "chr" prefix] \t start[int] \t end[int] \t gcContent[real, 0 to 1] \t genes[comma separated, optional] \n
```

Example, without and with genes; both are fine:

```
chr1    12171   12245   0.4595
chr1    12171   12245   0.4595  DDX11L1
```

If you have a small panel or want to call CNVs smaller than an exon (but not shorter than 120 bp), [segment the targets](https://github.com/GermanDemidov/segmentation_before_CNV_calling) before you annotate the `.bed` file.

### .cov file

A table of **average** coverage depths, one column per sample, with a header:

```
chr   start   end     Sam1     Sam2
chr1    11166636        11166864        2374.32 1224.54
```

- You can compute a `.cov` file per sample and merge them with `mergeFilesFromFolder.R`.
- `ngs-bits` reports average coverage. If your tool reports summed depths, divide by the region length, or set `averageCoverage=F` in `gc_and_sample_size_normalise()` in `generalHelpers.R`.
- On-target and off-target coverage go into separate `.cov` files. Off-target coverage may be missing for some samples; ClinCNV uses what is there.
- Do not round shallow coverage too much (0.0005 must not become 0.00).
- Sample names (column names) must match between `normal.cov`, `tumor.cov`, the pairs file and the BAF file names.

### B-allele frequency files (`.tsv`, one per sample)

No header. One line per SNV (no indels):

```
chrI[char] \t start[int] \t end[int] \t id[char, e.g. chr_pos] \t altAlleleFrequency[real, 0 to 1] \t depth[int] \n
chr1    2488153 2488153 chr1_2488153    0.4913  289
```

[helper_scripts/baf_extractor.py](helper_scripts/baf_extractor.py) writes these files from VCFs or BAMs, see [Preparing the input files](#preparing-the-input-files). Name each file after its sample (`TumorSample1.tsv`) and put tumor and normal files into one folder for `--bafFolder`. Instead of a BAF file the folder can hold the sample's VCF or gVCF (`TumorSample1.vcf.gz`, `TumorSample1_germline.g.vcf.gz`, ...): ClinCNV then runs `baf_extractor.py` on it itself (needs `python3`), see [doc/baf_extraction.md](doc/baf_extraction.md#vcfs-in-the-baf-folder). Samples with neither are called from coverage only. An optional `<TumorID>_somatic.tsv` in the same format with the tumor's somatic SNVs is used only for the whole genome duplication score in the output header, never for calling. ClinCNV writes its BAF plots and tracks into a `results` subfolder of that folder, so give every parallel ClinCNV process its own copy of it.

### Pairs file (tumor-normal)

One pair per line, tumor first:

```
TumorSampleFromPatient1,NormalSampleFromPatient1
TumorSampleFromPatient2,NormalSampleFromPatient2
```

Several tumors may share one normal.

### Trios file

One trio per line, sample names separated by commas, in the order child, mother, father.

## Preparing the input files

[doc/preliminary_steps.md](doc/preliminary_steps.md) explains the preparation in detail. In short, with [ngs-bits](https://github.com/imgag/ngs-bits):

**Annotate the .bed file:**

```
BedAnnotateGC -in $bedFile -out gcAnnotated.$bedFile -ref reference.fa
BedAnnotateGenes -in gcAnnotated.$bedFile -out annotated.$bedFile
```

**.bed file for whole genomes.** Take the chromosome lengths (for hg19 from [UCSC](http://hgdownload.cse.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes), adding a 0 start column) and cut them into windows:

```
BedChunk -in hg19.bed -n $sizeOfBin -out preparedBedHg19.bin$sizeOfBin.bed
```

**.bed file for off-target regions** of a panel or exome `$bedFile`:

```
# exclude 400 bp on each side of the targets
BedExtend -in $bedFile -n 400 | BedMerge -out extended_$bedFile
BedSubtract -in hg19.bed -in2 extended_$bedFile -out offtarget.bed
# 50 kb windows, drop windows shorter than 25 kb
BedChunk -in offtarget.bed -n 50000 -out offtarget_chunks.bed
BedShrink -in offtarget_chunks.bed -n 12500 | BedExtend -n 12500 -out offtarget_chunks_$bedFile
```

**Window size for genomes and off-target regions.** For shallow coverage (0.5x) use at least 25 kb windows; for 30x genomes 1 kb is fine. In between, choose the smallest window where 1) few windows have zero coverage and 2) the coverage of a window across ~30 samples looks roughly normal (`plot(density(coverages))` in R for 10-20 random autosomal windows). A long right tail means the windows are too small.

**Coverage:**

```
BedCoverage -bam $bam -in $bed -min_mapq 3 -out $sampleName.cov
# or with samtools (summed depth, divide by region length)
samtools bedcov $bed -Q 3 $bam > $sampleName.cov
```

**BAF files.** Easiest: put the VCF or gVCF of every sample into the `--bafFolder`, named `<sample>.vcf.gz` (or `.vcf`, `.gvcf(.gz)`, `.g.vcf(.gz)`, with an optional suffix like `<sample>_germline.vcf.gz`). ClinCNV runs the extractor on them itself and writes `<sample>.tsv` next to them, which later runs read directly. Samples without a VCF or BAF file are called from coverage only. Details: [doc/baf_extraction.md](doc/baf_extraction.md#vcfs-in-the-baf-folder).

To make the BAF files yourself (tumor counts from the BAM, a common-SNP panel for tumor-only, other filters): with [helper_scripts/baf_extractor.py](helper_scripts/baf_extractor.py), from the VCF of any common caller (it finds the allele counts itself: `AD`, `RO`/`AO`, Strelka2 tier counts, `DP4`, `AF` x `DP`, ...) and optionally the BAM. It writes the BAF files of both samples of a pair and an IGV track for each; see [doc/baf_extraction.md](doc/baf_extraction.md).

```
# tumor-normal: BAF of both at the normal's heterozygous SNVs
python3 helper_scripts/baf_extractor.py pair --normal-vcf $normal.vcf.gz --tumor-bam $tumor.bam \
    --normal-out bafs/$normal.tsv --tumor-out bafs/$tumor.tsv
# tumor-only: BAF of the tumor at a panel of common SNPs
python3 helper_scripts/baf_extractor.py tumor-only --panel panels/common_snps_af0.01_GRCh38.tsv.gz --bed $bed \
    --tumor-bam $tumor.bam --out bafs/$tumor.tsv
```

**Common SNP panel for tumor-only.** Build it once. [helper_scripts/build_snp_panels.sh](helper_scripts/build_snp_panels.sh) downloads (streams, nothing large is stored) GATK's af-only-gnomad sites VCFs, which hold the gnomAD allele frequencies for both builds, and keeps biallelic SNVs with population AF >= 0.01 on chr1-22 and X:

```
helper_scripts/build_snp_panels.sh panels                   # genome-wide, ~70 MB per build
helper_scripts/build_snp_panels.sh panels 0.01 hg19.bed hg38.bed   # only your targets
```

It writes `panels/common_snps_af0.01_hg19.tsv.gz` and `panels/common_snps_af0.01_GRCh38.tsv.gz`. A genome-wide panel works for every target set with `tumor-only --bed`. The sources and other options are in [doc/baf_extraction.md](doc/baf_extraction.md#building-the-panels).

## Full list of parameters

Defaults are in brackets. `Rscript clinCNV.R --help` prints the same list.

**Input and output**

| parameter | meaning |
|---|---|
| `--normal` | Coverage table (`.cov`) of normal samples: on-target, or genome windows for WGS. Required. For tumor-only it holds the tumors too. |
| `--tumor` | Coverage table of tumor samples. Switches to tumor-normal mode. |
| `--normalOfftarget`, `--tumorOfftarget` | Off-target coverage tables of normal and tumor samples. |
| `--bed` | GC-annotated on-target `.bed` file. Required. Gene names in the 5th column are copied to the output. |
| `--bedOfftarget` | GC-annotated off-target `.bed` file. |
| `--pair` | Pairs file, `tumor,normal` per line [`pairs.txt`]. |
| `--triosFile` | Trios file, `child,mother,father` per line. Switches to trio mode. |
| `--bafFolder` | Folder with BAF `.tsv` files of tumors and normals, made with `helper_scripts/baf_extractor.py`. A sample without one but with a VCF/gVCF in the folder gets it automatically. |
| `--out` | Output folder [`./result/`]. |
| `--colNum` | Column of the `.cov` files where the samples start [4]. |
| `--folderWithScript` | Folder with `clinCNV.R` [current folder]. |
| `--hg38` | Use hg38 cytobands (default hg19). |
| `--normalSample`, `--tumorSample` | Call only this sample (germline, tumor-only) or this pair (tumor-normal). All samples are still used to estimate the parameters. In tumor-only mode `--tumorSample` names the tumor (same as `--normalSample`). |
| `--reanalyseCohort` | Re-call every sample. Without it, samples that already have an output folder are skipped. |
| `--numberOfThreads` | Number of parallel workers; falls back to sequential if they can not be started [1]. |
| `--visulizationIGV` | Skip writing the IGV tracks (they are written by default). |
| `--noPlot` | Skip the additional plots. |
| `-d`, `--debug` | Print debugging information. |

**Germline and trios**

| parameter | meaning |
|---|---|
| `--scoreG` | Minimum log-likelihood score of a germline CNV [20]. As a guide: 30 is sensitive, 50 balanced, 100 strict. See [Bayes factor](https://en.wikipedia.org/wiki/Bayes_factor#Interpretation). |
| `--lengthG` | Minimum length of a germline CNV in data points (on- and off-target regions); the real minimum is this value + 1 [2]. |
| `--maxNumGermCNVs` | If a sample has more CNVs, the thresholds are raised and it is called again [10000]. |
| `--maxNumIter` | Maximum number of such re-calling rounds [3]. |
| `--superRecall` | After normal calling, also report CNVs of any length with a score above this threshold [10000, i.e. off]. |
| `--minimumNumOfElemsInCluster` | Minimum cluster size when the cohort is split into clusters of similar samples [10000, i.e. no clustering for usual cohorts]. 20-100 is reasonable for large cohorts. |
| `--clusterProvided` | File with `sampleID \t clusterID` lines to use your own clustering. |
| `--fdrGermline` | Iterations of the FDR estimate, 0 = off [0]. |
| `--polymorphicCalling` | `YES` calls polymorphic CNVs, `NO` skips them [NO]; a path to a `.bed` file of polymorphic regions excludes those regions from calling. |
| `--polymorphicGenotyping` | `YES` genotypes the polymorphic regions given with `--polymorphicCalling` [NO]. |
| `--mosaicism` | Call mosaic CNVs (copy numbers 1.1-2.9). |
| `--sex` | Override the sex of the sample given with `--normalSample`. |
| `--par` | chrX pseudoautosomal regions, e.g. `chrX:60001-2699520;chrX:154931044-155260560` [NO]. |
| `--panelGC` | Remove regions with more extreme GC content; useful for panels. |
| `--denoise` | Removal of systematic noise, 0 = off [0]. Experimental. Germline: strength of the robust PCA (a lambda multiplier, higher removes more). Tumor-normal and tumor-only: any value > 0 turns on a CNA-safe version that chooses the number of noise components itself, see [somatic manual](doc/somatic_CNA_analysis.md#denoising---denoise). |

**Somatic (tumor-normal and tumor-only)**

| parameter | meaning |
|---|---|
| `--onlyTumor` | Tumor-only mode. |
| `--scoreS` | Minimum log-likelihood score of a somatic CNA [100]. Rule of thumb: 100 for a ~500-gene panel, 200 for exomes. Keep it at 50 or above. |
| `--lengthS` | Minimum length of a somatic CNA in data points [9]. |
| `--maxNumSomCNAs` | Maximum number of somatic CNAs before the thresholds are raised [10000]. |
| `--minimumPurity` | Minimum purity of the main tumor clone, as a fraction (`0.2`) or a percent (`20`) [20]. |
| `--minimumClone` | Minimum cell fraction of any clone (fraction of all cells, not of tumor cells), as a fraction or a percent; smaller clones are not modelled [0.15]. |
| `--purityStep` | Step of the purity grid, in percent [2.5]. Use 5 to speed up WGS. |
| `--clonePenalty` | Penalty for each additional clone; increase it if you see false subclones [100]. |
| `--penaltyHigherCopy` | Penalty per CNA for each copy above 3; smaller values allow higher copy numbers at lower cell fractions [1]. |
| `--penaltyHigherCopyOneSegment` | The same per region of the CNA [0.003]. |
| `--penaltyUnusualCN` | Penalty per CNA for allele-specific states that need two independent events: both alleles changed, except 0/0, 2/0 and 2/2 (e.g. 3/2, 4/3, 3/3, 3/0). One-allele amplifications such as 15/1 are not affected. The default equals `--clonePenalty`, so such a state costs as much as an extra clone; set 0 for tumors with whole-genome doubling, where 3/2 is common [100]. |
| `--pnealtyHigherCopy`, `--pnealtyHigherCopyOneSegment` | Deprecated misspelled aliases of the two above. |
| `--clonalityForChecking` | Below this clonality, CNAs need a significant BAF deviation to be kept, so balanced CNAs (e.g. 2/2) below it are not called [0.3]. |
| `--filterStep` | BAF-based QC of CNAs: 0 = off, 1 = only for estimating the clonal structure, 2 = also for the final calls [1]. 2 is recommended for exomes, 1 for panels. |
| `--maximumSomaticCN` | Highest copy number considered; higher is slower [30]. |
| `--degreesOfFreedomStudent` | Degrees of freedom of the Student distribution for coverage; reduce (e.g. to 10) for data with many outliers [1000]. |
| `--guideBaseline` | Region you know is diploid, e.g. `chr4:54506451-190696238`, for samples where ClinCNV chose the wrong baseline (long homozygous deletions). |
| `--WGD` | The tumor has a whole genome duplication: its default state is 2/2 instead of 1/1, so no diploid region is needed as an anchor; copy numbers are reported in tetraploid terms. Needs `--tumorSample` (and `--normalSample` for tumor-normal). See [Whole genome duplication](doc/somatic_CNA_analysis.md#whole-genome-duplication). |
| `--notComplexTumor` | Do not model a second round of CNAs inside an earlier one. |
| `--shiftToTry` | For samples with a lot of allelic imbalance: which of the candidate diploid baselines to use (ClinCNV prints the candidates in the log) [1]. |

## Testing on simulated data

[doc/simulation_testing.md](doc/simulation_testing.md) explains how to generate synthetic cohorts with a known truth and score ClinCNV against it. The current tumor-normal benchmark, including a comparison with the code before 2.0.0, is in [doc/benchmark](doc/benchmark/README.md). The weakest point is still small subclones: clones near the `--minimumClone` limit (0.15) and balanced subclonal gains are often missed.

## Citing ClinCNV

- Germline CNVs: [bioRxiv 2022.06.10.495642](https://www.biorxiv.org/content/10.1101/2022.06.10.495642v1)
- Somatic CNAs in tumor-normal pairs: [bioRxiv 837971](https://www.biorxiv.org/content/10.1101/837971v1)
- Common CNPs: [PubMed 35597955](https://pubmed.ncbi.nlm.nih.gov/35597955/) (an advanced analysis that does not work fully out of the box)

ClinCNV performance was evaluated, among others, in [J Transl Med 2024](https://link.springer.com/article/10.1186/s12967-024-05468-1), [npj Genomic Medicine 2024](https://www.nature.com/articles/s41525-024-00436-6) and, for panels, [Briefings in Bioinformatics 2025](https://academic.oup.com/bib/article/26/1/bbae645/7922578). A presentation with about 60 slides on the method and results is in [doc/ClinCNV_thesis_presentation.pdf](doc/ClinCNV_thesis_presentation.pdf).

ClinCNV 1.x is part of the [megSAP](https://github.com/imgag/megSAP) pipeline; its original repository is [imgag/ClinCNV](https://github.com/imgag/ClinCNV), where a container of v1.18.3 is also linked.

The folder `PCAWG` holds the research version used for the PanCancer Analysis of Whole Genomes and is kept for historical reasons only.

Questions and problems: please open an [issue](https://github.com/GermanDemidov/ClinCNV_LLM/issues).
