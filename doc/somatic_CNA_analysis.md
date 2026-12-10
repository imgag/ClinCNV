# How to run `ClinCNV` for somatic analysis

`ClinCNV` calls somatic CNAs in two settings:

* **tumor-normal**: every tumor has a matched normal sample from the same patient (several tumors may share one normal). This is the most accurate mode and most of this document is about it.
* **tumor-only** (`--onlyTumor`): tumors without a matched normal, compared with a background of normal samples or of other tumors. See [Tumor-only calling](#tumor-only-calling) below.

What changed in version 2.0.0 for somatic calling (single-clone tumors, new `--minimumClone`, retuned clonal-structure defaults, about 10x faster calling) is listed in the [README](../README.md#whats-new-in-200) and in [CHANGELOG.md](../CHANGELOG.md).

Same as for _germline_ samples `ClinCNV` utilize on-target and (optionally) off-target coverage (explanation can be found [there](https://www.cell.com/trends/genetics/fulltext/S0168-9525(13)00127-3 ), but also `ClinCNV` may use _B-allele frequencies_ (BAFs) in _somatic_ mode. In brief, a CNV event may lead to changes in allele balance of point mutations (SNVs). The typical strategy on how to use signals from SNVs is 1) calculate read depths of SNVs for reference allele and alternative allele in both normal and tumor samples, 2) sub-select SNVs that are likely to be heterozgyous in normal tissue (which allele balance is close to 0.5 - half of reads support one allele and half support the alternative), 3) measure the deviation of allele balance from normal to tumor. For example, if a sample has normally diploid region and it has a SNV with _C_ as reference and _T_ as alternative, we may expect 50% of reads, aligned to that position, to have _C_ in their sequence and 50% should have _T_ - thus we have something close to 0.5 as a B-allele frequency at this position (more accurately, allele balance _can be modelled_ with binomial distribution with probability of success close to 0.5). But if the region was duplicated (e.g. region containing _T_ was copied and we end up with 2 genomic regions containing _T_ and 1 genomic regions containing _C_ in each cell), we expect ~33% of reads containing _C_ and ~66% containing _T_. Signal from B-allele frequencies helps a lot in somatic diagnositcs, it can help to detect allele-specific copy number changes, only B-allele frequency change may indicate Loss of Heterozygosity events and it significantly improves the accuracy of somatic calling. So we highly recommend you to obtain BAF data from your samples. `helper_scripts/baf_extractor.py` makes the BAF files from the VCFs of any common variant caller (or the BAMs), see [baf_extraction.md](baf_extraction.md).

## Targeted sequencing

1. Simple analysis, having only on-target coverage from the cohort of tumor and paired normal samples with the information about pairing described in `pairs.txt` file (generation of such files described in the documentation):
`Rscript clinCNV.R --normal normal.cov --bed bedFile.bed --tumor tumor.cov --pair pairs.txt`

2. Specifying output folder **(here and until the end of the numbered list instruction you should add the line to the line you got on the previous step)**:
`--out /your_output_folder`

The folder `somatic` will be created and results for each samples pair will be put in the corresponding subfolder.

3. Adding off-target coverage (off-target reads are beneficial in somatic context comparing to germline)

`--normalOfftarget normalOff.cov --tumorOfftarget tumorOff.cov --bedOfftarget bedFileOff.bed`

4. Playing with _Sensitivity_ and _Specificity_ balance (increase of the threshold `--scoreS` leads to higher _Specificity_ and lower _Sensitivity_ and vice versa, default value is 100, however due to size of CNAs and high level of noise due to usage of FFPE samples it is recommended to keep this value high):
`--scoreS 150`

5. Increasing or decreasing minimum length of detected variant (measured in data points, default 9):
`--lengthS 4`

6. Including B-allele frequencies. Files with BAFs need to be located into same folder `/example/BAFs` (tumor and normal mixed, no need to keep a special directory structure):
`--bafFolder /example/BAFs`. Due to different issues not all the samples may have BAF file, but you need to be sure that **at least one pair of tumor/normal samples has its BAF track** in the corresponding folder. The easiest way: put the VCF or gVCF of each sample into that folder (`Normal1.vcf.gz`, `Tumor1.g.vcf.gz`, `Tumor1_germline.vcf.gz`, ...) and `ClinCNV` makes the BAF files itself ([naming rule](baf_extraction.md#vcfs-in-the-baf-folder)). Or make the files of a pair yourself with
`python3 helper_scripts/baf_extractor.py pair --normal-vcf Normal1.vcf.gz --tumor-bam Tumor1.bam --normal-out /example/BAFs/Normal1.tsv --tumor-out /example/BAFs/Tumor1.tsv`
(the tumor can also come from a VCF, see [baf_extraction.md](baf_extraction.md#tumor-normal)).

7. Speeding up the cohort-wide steps (normalisation, parameter estimation) by using several cores:
`--numberOfThreads 4`
Pairs themselves are called one after the other; since version 2.0.0 this takes seconds to a few minutes per pair. To use more cores for a large cohort, split `pairs.txt` and run one `ClinCNV` process per part, each with its own copy of the BAF folder (`ClinCNV` writes its BAF results into it). Installing the `Rcpp` package makes somatic calling several times faster.

8. In case if you have prior knowledge on number of clones in your tumor and the clonal inference of `ClinCNV` was not accurate you can specify the penalty for additional clones (less penalty = more clones, at most 5; default 100, it was 300 before version 2.0.0):
`--clonePenalty 300`

Two more penalties shape the clonal structure: `--penaltyHigherCopy` (default 1, per CNA and per extra copy above 3) and `--penaltyHigherCopyOneSegment` (default 0.003, per region and per extra copy above 3). Smaller values allow higher copy numbers at lower cancer cell fractions. `--penaltyUnusualCN` (default 100, per CNA) is a prior against states that need two independent events: both alleles changed, except homozygous deletion 0/0, copy-neutral LOH 2/0 and balanced gain 2/2 (so 3/2, 4/3, 3/3, 3/0 are penalised, 1/0, 2/1 or 15/1 are not). Without it, the model could explain the CNAs of a missing middle clone with such states in a neighbouring clone instead of paying `--clonePenalty`. With `--WGD` (see [Whole genome duplication](#whole-genome-duplication)) the states are counted from 2/2 instead, so 3/2 or 2/1 are single events there and are not penalised. The old misspelled flags `--pnealtyHigherCopy` and `--pnealtyHigherCopyOneSegment` still work. The defaults were tuned on simulated data (see [benchmark](benchmark/README.md)); noisier real data may need a higher `--clonePenalty`.

9. Variants' QC filtering (`--filterStep`, default 1). This parameter may have 3 values: 0, 1 or 2. 0 means that no QC filtering of variants is performed. 1 means that QC filtering is performed only at the first step of the algorithm (clonal structure inference). 2 means that even final calls will be QC filtered. It is recommended to set it equal to 2 for WES and to 1 for gene panel sequencing.
`--filterStep 0`

10. Usually, starting from some cancer cell fraction and below this value the results become non trustable (most of them are false positives). This value depends on the quality of your data: for high coverage WES variants of 5% CCF can be called while for low-coverage targeted panel sequencing better keep it above 20-30%. The default is `--clonalityForChecking 0.3` (0.4 before version 2.0.0). For example, if you trust variants down to a cancer cell fraction of 20%, specify:
`--clonalityForChecking 0.2`
Variants below this clonality are kept only if their BAF deviation is significant, so no allele-balanced variants (for example 2/2 gains) will be called below it. A lower value finds more real subclonal CNAs on good data, a higher value protects noisy data from false low-clonality calls. The model itself has two limits. `--minimumPurity` (default 20%) is the smallest allowed purity of the main tumor clone. `--minimumClone` (default 0.15) is the smallest cell fraction of any clone, given as raw purity (fraction of all cells, not of tumor cells): clones below it are removed from the model, so no CNA is called with a smaller clonality. Both accept a fraction (`0.2`) or a percent (`20`). For example, to call nothing below 25% cell fraction:
`--minimumPurity 25 --minimumClone 0.25`

11. If you want to call only one particular pair of samples, you need to specify their IDs:
`--normalSample IDofNormal --tumorSample IDofTumor`

12. In case some particular sample was called incorrectly and you see a large stretch of homozygous deletion (>10MBs), you may point `ClinCNV` to this mistake by providing a parameter guiding a diploid baseline:
`--guideBaseline chrN:X-Y`
where chrN:X-Y is the coordinate of this long stretch of homozygous deletion. `ClinCNV` will consider this part as diploid and re-call the sample. (Don't forget to specify samples' IDs from step 11).

13. If you do not want to bother with the interpretation of 2 rounds of possible CNVs (or your tumor samples are untreated and early stage), you may turn the support of the 2nd round of CNVs off:
`--notComplexTumor`

14. If the tumor has a whole genome duplication and no diploid region to anchor the baseline, run it again with `--WGD` (with the sample IDs from step 11). See [Whole genome duplication](#whole-genome-duplication).

## Whole genome duplication

A clean whole genome duplication (WGD) turns 1/1 into 2/2, 2/1 into 4/2 and so on. Coverage ratios and BAFs stay the same, so `ClinCNV` takes the most common balanced level as 1/1. It finds the WGD only when a region stayed diploid (1/1 in a tetraploid tumor): such a region looks like a homozygous deletion and can be given with `--guideBaseline`. Without such an anchor the tumor is described in diploid terms, usually with a main clone and a second clone at about half of it (see below), and the copy numbers are wrong.

**`--WGD`** tells `ClinCNV` that the default state of one tumor is 2/2. It needs `--tumorSample` (and `--normalSample` in tumor-normal mode), because it is a decision about one tumor:

```
Rscript clinCNV.R ... --normalSample Normal1 --tumorSample Tumor1 --WGD          # tumor-normal
Rscript clinCNV.R --onlyTumor ... --tumorSample Tumor1 --WGD                       # tumor-only
```

With `--WGD`:

* The balanced level that covers most of the genome is the 2/2 baseline (with `--guideBaseline`, the region given is taken as 2/2).
* Every state a/b of the tumor clone is modelled relative to the 2/2 genome: 2/2 is the default state (not reported), 1/1 is a loss, 2/1 a single-copy loss, 3/2 a single-copy gain, 4/0 copy-neutral LOH. `--penaltyHigherCopy*` start above 5 copies instead of 3, and `--penaltyUnusualCN` counts the changed alleles from 2/2 (so 3/1, 1/1 and 3/3 are two-event states, 0/0, 4/0 and 4/4 are not).
* `major_CN_allele`, `minor_CN_allele` and `tumor_CN_change` are absolute copy numbers of the tetraploid tumor; `tumor_clonality` and the clonalities in the header are cell fractions; `CN_change` is the average copy number over all cells, as without the flag. The `state` column says `IMBALANCE` for copy-neutral states with both alleles present (3/1), `LOH` for 4/0, `AMP`/`DEL` relative to 4 copies. The header ploidy is about 4.
* Plots and IGV tracks use the same scale as the output: in `_CNAs_plot.png` the coverage panel shows the average copy number over all cells with the 2/2 baseline at 2 (1 + P) (P is the main purity, written above the panel), the copy-number panel and the colours count from 2 copies per allele (blue above 2/2, red below), and the clonality barplot and chromosome plot count gains and losses from 4 copies and show clones as cell fractions. The per-CNA plots show `CN_change` on the axis and the tetraploid state in the title.
* Male chrX/chrY are expected at 2 copies in tumor cells.
* Only tetraploid tumors are modelled (no second doubling).

Technically, a state a/b at purity p has coverage (2 (1 - p) + p (a + b)) / (2 + 2p) relative to the baseline. For a subclone at cell fraction f in a tumor of purity P this is exact with a model purity f' = f / (1 + P - f) (same coverage and BAF), so the clone search is unchanged and the output converts f' back to f.

On 9 simulated tetraploid tumors without a diploid region (6 tumor-normal, 3 tumor-only), the share of detected CNAs with the right copy number went from 15%, 31% and 13% without the flag to 91%, 77% and 69% with it, and the main purity was within 0.02 of the truth in every tumor-normal case; see [simulation_testing.md](simulation_testing.md#whole-genome-duplication). Whole-genome views, SNV VAF histograms and ClinCNV's own plots of three of these tumors, with and without `--WGD`: [wgd_example](wgd_example/README.md).

### Is my tumor genome-doubled? The `##WGD evidence` header line

Every somatic output (tumor-normal and tumor-only, with or without `--WGD`) has a line like

```
##WGD evidence (baseline 1/1): SNV score 2/2 vs 1/1 baseline: 47.0 (log-likelihood ratio; 254 somatic SNVs in CN-neutral regions, clonal peak at VAF 0.35, 62 SNVs in the extra WGD peak at VAF 0.175; >= 20 is strong evidence for 2/2); clone 0.325 is 0.46 of the main clone 0.7, which is also how a WGD tumor of purity 0.538 looks without --WGD (coverage and BAF can not tell the two apart); Bielski et al. 2018 (major CN >= 2 on > 50% of the autosomes): 0.056 - not met; LOH fraction: 0.044 (> 0.5 hints at WGD); ploidy: 2.01 (> 2.7 hints at WGD); whole genome duplication is suspected, try to rerun with WGD flag!
```

The last sentence is added (only without `--WGD`) when the SNV score is >= 20, the LOH fraction is above 0.5 or the ploidy above 2.7. If the calls already have major copy number >= 2 on more than half of the autosomes (a diploid anchor was found), the line says so instead.

**SNV score.** It needs the somatic SNVs of the tumor in `<bafFolder>/<TumorID>_somatic.tsv` (same 6 columns as a BAF file; `helper_scripts/baf_extractor.py --somatic-vcf` writes it, see [baf_extraction.md](baf_extraction.md#somatic-snvs-for-the-wgd-score)). They are used only for this score, never for calling. A mutation that arose before the doubling sits on 2 of the 4 copies, a later one on 1. Without the file the score is NA and the other parts are still reported.

Only somatic SNVs of autosomal regions without a called CNA are used. With the main clone purity P from the run, a diploid tumor has its clonal SNVs at VAF x = P/2 (one copy of 1/1). The 1/1 model is that peak, the subclones `ClinCNV` found, a neutral-evolution tail of subclonal SNVs (VAF density 1/v^2) below x and uniform noise. The 2/2 model adds one peak, and the score is the log-likelihood ratio (natural log, >= 0):

* a peak at x/2. A WGD tumor of purity p is usually fitted without `--WGD` with its main clone at 2p/(1+p) (pre-WGD SNVs on 2 of 4 copies then sit at x) and a second clone at about half of it: post-WGD SNVs (1 of 4 copies) sit at x/2. To a diploid model a tetraploid cell is two diploid "half cells", so coverage, BAF and SNV VAFs of the WGD tumor are exactly those of a diploid tumor whose main clone split into two halves. What tips the balance is that a real diploid subclone at exactly half of the main clone is a coincidence, while the WGD predicts it; a subclone that `ClinCNV` found away from half (more than 0.05 off) gets its own peak in both models.
* a peak at 2x (if P < 0.5): the WGD tumor fitted with its main clone at p/(1+p); pre-WGD SNVs then sit at 2x = P, where no diploid clone can put a clonal SNV of a CN-neutral region.

On simulated data (300 somatic SNVs per tumor, about 250 of them in CN-neutral regions) the score was 27 to 90 for 8 of 9 WGD tumors and below 10.1 for all 13 diploid tumors; the missed WGD tumor had its second clone estimated at 0.43 of the main clone, just outside the 0.05 tolerance. Diploid tumors with a real subclone at half of the main clone that `ClinCNV` did not report can score high: treat the score as evidence, not proof. Somatic calls must be free of germline variants (a matched normal or a good panel of normals), since germline SNVs at VAF 0.5 can look like a pre-WGD peak in pure tumors. Exomes with few somatic SNVs (tens) give small scores.

**Heuristics on the calls.** Bielski et al. 2018 (Nat Genet 50:1189) call a tumor genome-doubled when more than 50% of the autosomal genome has major copy number >= 2. Without `--WGD` and without a diploid anchor this is rarely met, because the WGD is not seen; with `--WGD` it is met by construction. The LOH fraction (minor copy number 0) and the ploidy are also given; LOH on more than half of the genome or a ploidy above 2.7 are commonly taken as signs of WGD. All three are computed on targets (autosomes), ignoring clonality.

## Denoising (`--denoise`)

Systematic noise that does not cancel between a tumor and its normal (a different capture lot, FFPE tumors against blood normals, library quality) makes the log ratios noisier and costs sensitivity. `--denoise 1` (any value > 0) removes it in tumor-normal and tumor-only mode. It is experimental and off by default; without the flag the results do not change.

The germline `--denoise` (robust PCA) can not be used for tumors: a CNA that is shared by many tumors (a recurrent arm gain) or covers a whole arm is low rank too, and robust PCA removes it with the noise. In the somatic version the noise components are learned only from the high-pass part of the coverage, i.e. each sample's log coverage minus its running median along the genome (31 targets). CNAs are piecewise constant along the genome and stay in the running median; systematic noise is specific to each target and stays in the residual. Short runs that the running median keeps (focal CNAs, homozygous deletions) are masked before the components are estimated. The number of components is the number of singular values above what pure noise would give (at most a third of the samples, 0 = nothing removed). Each sample's weight on each component is a robust regression of its residual, and the fitted noise is divided out of the coverage. Normals and tumors are denoised together (tumor-normal: before the log ratios and noise levels are computed; tumor-only: before the noise levels of regions and samples are estimated). Only autosomes are denoised. The output header gets a line `##denoising (autosomes, on-target): k noise component(s) removed`; k = 0 means the data had no noise structure the method could find.

Use it with at least about 10 samples. It can not remove noise that varies smoothly over megabases (genomic waves): along the genome that is indistinguishable from a CNA. On simulated cohorts with arm-level, whole-chromosome and recurrent CNAs (in 50-80% of tumors) it kept 95-100% of the CNA signal, brought the noise back to the noise-free level and recovered most of the CNAs that the noise had hidden; on noise-free cohorts it changed almost nothing. It does not resolve the ambiguity between n/1 in a clone and (n+1)/1 in a smaller clone, which can flip either way. On noise-free data it usually finds 0 or 1 component (the noise of the cohort median) and the calls stay practically the same, but the clone structure of a few tumors can change either way, so use it when the data are noisy rather than by default. Details: [benchmark/systematic_noise_removal_performance.md](benchmark/systematic_noise_removal_performance.md).

## WGS

The same, but step 3 has to be skipped (genomes have no off-target reads). Somatic WGS calling has not been validated systematically. For long runtimes, increase the purity step:

`--purityStep 5` instead of default `--purityStep 2.5`.

## Tumor-only calling

Without a matched normal, `ClinCNV` compares each tumor with a background of samples sequenced the same way. Use 20 or more background samples, and use BAF files and off-target coverage whenever you have them: without a matched normal, purity, clonality and LOH calls rely heavily on them.

The background does not have to be normals. A cohort of tumors works as its own background (no normals at all), as long as their CNAs are not recurrent and frequent: if the same region is gained or lost in a large part of the cohort, the background median shifts there and that CNA is missed or called with the wrong copy number. Scattered CNAs, each in a few tumors, are handled by the robust estimators (medians and robust scale estimates per region and per sample). Tumor types with very frequent arm-level events (for example +7/-10 in glioblastoma) are better called against normals, or against a cohort that mixes several tumor types.

Put the tumors and the background samples into the same coverage tables (`--normal`, and `--normalOfftarget` for off-target), and the BAF files of the tumors into `--bafFolder`. The quick way is to drop the tumors' VCFs or gVCFs into that folder instead: `ClinCNV` makes the BAF files itself ([naming rule](baf_extraction.md#vcfs-in-the-baf-folder)). BAFs from a common-SNP panel counted in the BAM, as below, are better, because a VCF only has the sites the caller reported.

Without a normal, the BAF of a tumor is measured at a panel of common germline SNPs (population allele frequency >= 0.01). Build the panel once with `helper_scripts/build_snp_panels.sh`, which streams GATK's af-only-gnomad sites VCFs (gnomAD allele frequencies) for hg19 and GRCh38, then make a BAF file for each tumor from its BAM (a tumor VCF works too, but has only the sites the caller reported):

```
helper_scripts/build_snp_panels.sh panels    # once: panels/common_snps_af0.01_hg19.tsv.gz and ..._GRCh38.tsv.gz
python3 helper_scripts/baf_extractor.py tumor-only --panel panels/common_snps_af0.01_GRCh38.tsv.gz \
    --bed bedFile.bed --tumor-bam Tumor1.bam --out /example/BAFs/Tumor1.tsv
```

Details and other panel sources: [baf_extraction.md](baf_extraction.md#tumor-only). Then call:

```
Rscript clinCNV.R --onlyTumor --normal normals_and_tumors.cov --bed bedFile.bed \
  --normalOfftarget normals_and_tumors_off.cov --bedOfftarget bedFileOff.bed \
  --bafFolder /example/BAFs --out /your_output_folder --scoreS 150
```

Add `--tumorSample TumorID` (or, as before, `--normalSample TumorID`) to call one tumor only; all samples are still used to estimate the background. Germline CNVs of the tumor are reported too, since there is no normal to subtract them. The other somatic parameters (`--scoreS`, `--lengthS`, `--minimumPurity`, `--minimumClone`, `--clonePenalty`, `--purityStep`) work as in the tumor-normal mode; tumor-only allows up to 4 clones. Homozygous deletions at purity 0.8 or higher are only called when the tumor has a BAF file.

**Baseline.** Tumor-only scales each tumor so that the median of its chromosome medians is the diploid level. With a BAF file, the arms whose heterozygous SNPs keep a BAF of 0.5 (allele-balanced arms) are found as in tumor-normal mode, and the lowest cluster of their coverage medians becomes the baseline if it lies below that median (a tumor with many gained arms, where the median sits on a gain). A balanced level above the median is not taken by default: with few 1/1 arms it is usually a balanced gain (2/2), which explains coverage and BAF exactly as well as 1/1 (the same ambiguity as a whole genome duplication). The BAF sites are taken as germline SNPs, so the BAF file should come from a panel of common SNPs (gnomAD allele frequency > 1% for exomes, > 5% for genomes, see above); a site with a BAF between 0.05 and 0.95 counts as heterozygous. `--guideBaseline chrN:X-Y` sets the baseline to a region by hand, and `--shiftToTry 2` (or higher) takes the next balanced level, as in tumor-normal mode.

On simulated data (see [simulation_testing.md](simulation_testing.md)) tumor-only finds most clonal CNAs with high precision, but subclones below a cell fraction of about 0.25 are often missed.





# How to interpret results

If you **have time** (e.g., you are analysing a single sample in clinical context), you go through the pictures and table with variants. You may recall the sample if you do not like the results.

If you **do not have time** but need to analyse thousands of samples, you identify suspicious samples and then re-analyse them or remove from the analysis. Suspicious samples are the ones with large FDR (QC value provided in the header of `ClinCNV` output files, more than 10% is a lot), the ones that have a lot of CNAs large part of them is LOH variants (it may happen when samples' labels are mixed up), samples with many short homozygous deletions. If a sample has large FDR, but less than 20%, it is usually possible just to filter out false positive variants (the ones with no deviation in B-allele frequencies). If it is bigger, may be it is easier to remove the sample. If there is a long (>10MB) homozygous deletion in the results, it is a sign that this sample is actually tetraploid (or more) and you need to apply step 12 from the list above to re-call this sample. And if you need to analyse hundreds of samples - scroll this doc until the header "I do not have time".

## I have time!

You will have two output folders 1) IGV tracks and summary of BAF deviations on chromosome's arms level (located in your BAF folder in subfolder `/results`), 2) CNA calling results with IGV tracks and clonality plot (located in your output folder in subfolder `/somatic/`).


### BAF visualisation

_This part is explanation of the weird plots you will get in the folder with `baf` files you've specified. If you run `ClinCNV` for the first time, you may skip this part._

#### Barplots of deviated positions per chromosome arm
You can find there barplots showing number of chromosome arms with significant deviations in BAFs between tumor and normal samples. They show proportion of SNVs with significantly (p-value<0.01) different BAFs within the tumor-normal pair, thus, 1.0 indicates that 100% of SNVs have deviations in BAFs (thus can indicate presence of aneuploidy with high tumor content in the particular sample and chromosome arm), 0.0 indicated that 0% of SNVs have deviations. By random, we expect less than 5% of SNVs having deviations, even if no CNAs happen in particular region - since quite a lot of SNVs are false positives due to alignment problems, this number is not equal to 5%.

![Barplot of deviated BAFs on chromosome arm level][BAF_barplot]

In this particular sample we can see some chromosome arms marked with red bars, which means they are not used for normalisation, but we can see that 1) those chromosome arms have small amount of SNVs (less than 10 and we mark such chromosome arms as "not suitable for normalization" since we know nothing about their CNA status - as well as sex chromosomes but for simplicity reasons), 2) they are from chromosomes which short p arms are "empty" (below we will call "p" arm as left arm and "q" arm as right arm since they are oriented like this in human reference genome). We can conclude that it is highly likely that this sample does not have long CNAs that affect SNVs or such CNVs are presented only in clones with low clonality so the deviation is undistinguishable from normal. The advantage of such samples is that they can be (most likely) efficiently normalised since all the chromosome arms (except "empty" ones and sex chromosomes) are used for normalisation, and more data leads to more accurate estimation of statistical parameters.

![Barplot of deviated BAFs on chromosome arm level][BAF_barplot_more]

In this particular example we can see that part of chr1 left arm is affected by CNVs (or there could be a aneuploidy with small tumor content) and even larger part of chr1 right arm affected by CNAs (or it could be aneuploidy with higher tumor content). Other chromosome arms may be analysed in a similar manner (chr13 right, chr14 right, chr16 right, chr17 left and right, chr18 right, chr19 left, etc.).

![Barplot of deviated BAFs on chromosome arm level][BAF_barplot_even_more]

In this sample almost all the chromosomes were likely to be damaged by CNAs. We take the least damaged chromosomes for the internal normalization (some of chromosome arms are indicated with orange color which means that they have >5% of BAFs significantly deviated, but we still had to take them into normalization procedure since the amount of "normal" material was too low), however you may expect higher level of noise in such samples due to small amount of "seemingly normal" material for normalization.

#### IGV tracks of BAFs

_This section describes the BAF tracks generated for IGV visualization. May be skipped in the beginning._

You can find 3 IGV BAF tracks per pair tumor/normal in the BAF folder.

First two tracks (named according to tumor and normal samples) contain just germline heterozygous positions (green) and how did they change in tumor (dark red):
![IGV track of BAFs][BAF_track]

At the chromosome level it may look like depicted below - you can see that dark red dots are signficantly deviated from germline ones in the right arm and somehow different in the left arm of the chromosome which may be caused by 1) clonality of the event happened with the left arm is lower than clonality of the event on the right, 2) event on the left is duplication with 3 alleles except 2 in normal while the event on the right is a heterozygous deletion or LOH event, 3) the event on the left may be a duplication of high copy number with the low clonality while the event on the right can be a duplication of extra high copy number with almost 100% purity of the tumor sample. Only looking at coverage plots (and running `ClinCNV` of course) may help you to understand what actually happened.

![IGV track of BAFs][BAF_track_chr]


The third track shows p-values less than 0.05. Red segment means "BAFs for particular SNVs in this segment are significantly different between normal and tumor samples", blue segment shows "the difference is not significant at 0.05 level". As you can see on the left part of the track, only bunch of SNVs may show us a CN change - there are a lot of CNAs not significant at 0.05 level while in general we can clearly see a shift. This plot is especially useful for sanity checks of `ClinCNV` results together with coverage plots. If red segments (or "saw" of small red pikes) match with the detected CNAs, then you can trust the results.

![IGV track of BAFs][BAF_track_plus_pvals]

For the "normal" genomic regions you may expect this plot to look like below - almost straight line (5% of SNVs will show p-value < 0.05 at random). There is some evidence of a focal CNA on the right arm of the chromosome (red pike), however it is inconclusive without checking the coverage plot.

![IGV track of BAFs][BAF_track_plus_pvals_norm]

An investigator has to be especially careful with balanced copy number changes (thus, both alleles were duplicated or even triplicated) - they show no deviation in BAF patterns and only coverage may help you to solve this case. However **`ClinCNV` can not detect whole genome du- and triplications if no normal regions left in the genome**.



### IGV tracks of coverage and BAFs and results folder

_This step is useful if you go into in-depth analysis of each CNA in IGV. Useless otherwise (if you want to assess the general quality of the calls)._

In folder `/your_output_folder/somatic/tumor_sample-paired_normal_sample` you can find IGV tracks, clonality plot and `.tsv` file with the results table.

#### IGV tracks

There are 2 tracks - first is `.seg` file with CNAs detected and second is file with tumor copy number relative to normal copy number. In other words, both plots are "centered" around copy-number 2 since we assume that germline sample is diploid (except males and sex chromosomes where we assume copy number 1) and both plots depict tumor copy number. Again, internally we apply log-transformation, that's why vertical distances between segment may be misleading since depicted values are just ratios.

For tumor with high purity you could see something like this:

![IGV track of copy number][IGV_tracks_high_clonality]

For low purity tumor segments are much less distant from the horizontal line `y=2`.

![IGV track of copy number][IGV_tracks_low_clonality]

Sometimes you can see copy number segments which are located exactly at `y=2` line. These are lines indicating copy-neutral loss-of-heterozygosity. Usage of BAF tracks and coverage tracks together is necessary for visual inspection of LOH events.

If you visualise both BAF and coverage tracks you should see something like:

![IGV track of copy number][IGV_tracks_all]

It is important to check visually if the predictions match both coverage and BAF patterns. At this plot not the most complicated tumor is shown - sometimes literally whole sample is detected as copy number alterated (with different events there), and, unfortunately, `ClinCNV` does not contain all the answers to the tumor structure. You still have to investigate complex cases yourself.

At the chromosome level a complex case may look like:

![IGV track of copy number][IGV_tracks_chrom]

Note - at the p-arm (left) B-allele frequency changed from 0.5 to almost 0/1, but the coverage increased. If a "classic" duplication happens, this region has to be duplicated around 10 times (BAF balance will move from 0.5 to ~0.1-0.9), and we don't see such a huge increase in coverage. Thus, this coverage/BAF pattern may indicate loss-of-heterozygosity event followed by a low-copy duplication.


### Sub-clonal structure of samples

#### Clonality plots

_This part describes clonal structure of sample and the plots describing the sub-clonal structure generated by ClinCNV_

Each tumor sample may contain sub-clones - parts of tumor that share some unique variants between them which are not presented in samples that do not belong to this particular sub-clone. Further sub-clones may be divided into more sub-clones, etc. `ClinCNV` does not try to build a tree of somatic evolution for sub-clones, however it is crucially important to identify all these sub-clones and classify detected CNAs according to the abundance of such sub-clones.

`ClinCNV` divides all the possible purities into intervals (from `--minimumClone`, by default 0.15, to 1.0 with the step `--purityStep`, by default 2.5%) and identifies from 1 up to 5 distinct sub-clone purities that help to explain big parts of variation in detected CNAs. `ClinCNV` does not try to estimate clonal structure if no CNAs were detected.

The first plot - heatmap of the likelihood landscape of variants detected in the sample, red color denotes "pretty unrealistic", blue - the opposite, darker is more likely. On y-axis you can see possible purities of the biggest clone, on x-axis - possible purity of the second biggest clone. You may see 2 main types of heatmaps: "stripe" and "ellipsoid":

Low purity "stripe" pattern            |  High purity "stripe" pattern
:-------------------------:|:-------------------------:
![Heatmap of likelihood landscape][stripe_low_clone]  |  ![Heatmap of likelihood landscape][stripe_high_clone]
 
Stripe pattern basically means that, according to `ClinCNV`, this tumor contains only 1 clone or 1 major clone + 1 subclone of that major clone, and subclone inside the major clone is large (at least 80% of the major clone) - if the sublone is smaller, we will see "ellipsoid" pattern:

Low purity "ellipsoid" pattern            |  High purity "ellipsoid" pattern
:-------------------------:|:-------------------------:
![Heatmap of likelihood landscape][ellipsoid_low_clone]  |  ![Heatmap of likelihood landscape][ellipsoid_high_clone]

Ellipsoid pattern means that there are at least 2 clones and 1 clone is not enough to explain the tumor's variants. All these rules described are not always true. You may see multiple clones and elliplsoid pattern, however it will most probably mean that the minor clones have small length and low likelihood.

Rarely you may see other complex patterns, most often they happen when 2 clones is not enough. In this case you should look at the barplot in your results directory.

Example of complex pattern         |  Example of complex pattern
:-------------------------:|:-------------------------:
![Heatmap of likelihood landscape][strange_pattern]  |  ![Heatmap of likelihood landscape][strange_pattern2]

When more than 2 clones are presented 2D heatmap representation becomes non relevant. You can check the full clonal structure at barplots.

At X axis of this barplot you can see all the potential purities we've investigated. At Y axis - length in MB. Each purity has 4 bars: brown for copy-number neutral changes (loss of heterozygosity), blue - for duplication of copy number 3 and 4, dark blue - duplications of high copy number, red - for deletions. White marks at barplot shows lengths of variants. Number on top of the bar shows the number of variants.

In this particular tumor we can see one major clone with purity of 0.325. It contains 3 duplication of copy number 3 or 4 (blue bar) and 3 deletions (red bar).
![Barplot of clonal landscape][barplot_one_clone] 

In this tumor we can see 2 clones: major with purity 0.775 and minor with purity 0.175. Small clone contains only duplications of small copy number (7 in total) and big clone - only deletions (four cases).
![Barplot of clonal landscape][barplot_two_clone]

And in this example we see 3 clones at 0.3, 0.4 and 0.725, all of them have different variants, only the smallest clone has duplications of high copy numbers (>4) and all clones have copy-number neutral LOH events.
![Barplot of clonal landscape][barplot_multiple_clone]

`ClinCNV` was never intended to be a tool for clonal evolution reconstruction, however, it makes corrections according to number of clones. But `ClinCNV` can still make mistakes. If `ClinCNV` tells you that there are 2 clones and you are absolutely sure that there should be only 1 clone, you can increase the penalty for a new clone with the flag, e.g.: `--clonePenalty 300` instead of the default 100. Decrease this parameter if you want the tool to be more sensitive to different clones. This parameter does not affect the heatmap explained above - use it as a guide for choosing the penalty for additional clones in complex cases.


### CNAs visualization plots

_This part is fun to read (and important)_

As the result, `ClinCNV` produces several types of plots. At first, this plot shows the CNAs at different chromosomes. Some researchers prefer this visualization.

![Chromosomal plot][chrom_plot]

Red color denotes deletion, blue color denotes duplication, the color intensity shows the sub-clonal fraction of tumor cells harboring this variant. We can see that at chr11 the deletion was fragmented (same cancer cell fraction but multiple deletions occur) - this is not usual for `ClinCNV` and usually it shows that something real happened there (e.g., microduplications, so the non-deleted regions are, technically, LOH), however, it may still be a technical artifact. Increase the minimum length of the detected variant to get rid of this if you don't like it (step 5 from the list of commands above).

We also provide a plot of allele-specific copy-number changes. The vertical lines show the borders of chromosomes (and chromosome arms), horizontal purple lines on two bottom panels show integer copy-numbers.

![Allele specific plot][allele_cna_plot]

This is the same sample as before, but in another representation. The top panel shows B-allele frequency track (more accurately, the maximum likelihood of the closest possible BAF), the middle panel shows coverage, the bottom panel shows allele decomposition. Let's discuss this plot a bit more.

**The colors.** __Black points__ denotes data points (it does not distinguish between off-target and on-target data points). It may be BAF (top panel) or log-ratio of coverages (middle panel). Different colors at 2 tops panels denote different type of CNAs: brown colors indicates the presence of LOH, blue color shows presence of duplication, red color represents deletion. Lines are drawn "where it is expected". If you see a CNA when the lines do not intersect with the black dots - don't trust these calls, something different happened there. What could happen is the 2nd round of CNAs - when one CNA happens and then some other happen within the borders of the previously found CNA - but we will discuss it later.

**The bottom panel.** For duplications when one of the alleles remained normal (one copy), we chose to show it with green color. Everything that was duplicated is depicted with blue color. Red color shows the deletion. May be it would be more natural to show it with green color (since one allele remained "normal"), but we have tried that color scheme and decided to show it with red - in order to get the attention. **Horizontal black bars** show allelic copy-numbers. Let's look at chr5. There is a horizontal bar at copy-number 1 and the same bar at copy-number 3 - which means that total copy-number is equal to 3 and the minor allele has copy-number 1. Chr9? One allele was deleted so the black bar dropped to 0 copies, but another bar is a copy-number 2 - it indicates LOH event. Intensity of the color shows the cancer cell fraction of the variant.

_Easy, yes?_

Let's move to more complicated examples.

![Allele specific plot][somatic_2nd_round]

I recommend to open this file in a separate window and inspect the variants manually. It is a panel sequenced sample, almost all these black dots of coverage are off-target data. Let's check the chr2. It looks inconsistent! Coverage profile at chr2q shows that there are several deletions, but the allelic plot shows there is only one! And BAF lines also did not change!

The answer is: **several rounds of CNAs happened in chr2q**. So there was a duplication __after__ a deletion -- that's why the coverage profile changed, but allelic decomposition did not. But why it is not a separate CNA you'll ask - and you'll be right! I suggest you to look at chr5q. Coverage drop here indicates a small deletion. But BAF strongly suggests: it is A BIG DELETION in a large sub-clone. **Whom will we trust?** They both are right (at least be believe so). Probably LOH happened first and then - deletion of this part. **You can turn a second round of CNAs calling off**. Step 13. Doctors don't like this 2nd round of CNAs -- but otherwise for some samples calls will be segmented: it will be LOH for SNV-rich regions and deletion for SNV-free regions. So may be better turn it off until you will see something really weird. `ClinCNV` does not reconstruct evolutionary history of changes and it may miss the nested structure of CNAs - the tool is created for accurate segmentation and calling, other tasks should be performed during post-processing. Moreover, 2nd round of CNAs is downweighted comparing to more simplistic explanation - but sometimes data says this.

Tetraploidy and something could also be an explanation - however, we can not be sure. We prefer to assume that the tumor is mostly diploid and recover the clonal structure with this complex modelling rather than increasing ploidy. `ClinCNV` works with tetraploid tumors under condition that at least part of the sample remained diploid.

Even though, `ClinCNV` may be terribly wrong. E.g. in this situation (pictured below) due to not so big number of SNVs `ClinCNV` allowed extremely long homozygous deletions. This sample has to be recalled with step 12: `--guideBaseline chrN:X-Y`, where baseline should be at the same level as homozygous deletions. We can see that chr4 is "homozygously deleted" in this call - so put `--guideBaseline chr4:54506451-190696238` -- approximate coordinate of the homozygous deletion. Of course you may use homozygous deletions from chroms 10 or 18 as the baseline - but better choose it as long as possible.

![Allele specific plot - wrong calls!][clincnv_wrong]

For correction of mistakes not only the baseline can be changes, but also filtering step (step 9). In general, QC filtering of variants improves calling of variants, but if the tumor has at least one small cancer cell fraction sub-clone - this filtering may distort the calls. Try to turn it off (set to 0).


### Results table

Results of somatic CNA calling are summarised in a table:

![Table of results][results_table]

Top three lines just show the type of the analysis, the `ClinCNV` version used and when the analysis was finished and may be ignored.

The fourth line is informative (the last header line, `##WGD evidence`, is explained in [Whole genome duplication](#whole-genome-duplication)). At first, _QC_ shows predicted False Discovery Rate. It is measured as the percentage of CNVs that were detected as allele imbalanced, but show no deviation in BAFs. _gender of sample_ is, actually, gender of sample. Then there is estimated ploidy (rarely equal exactly to to 2 even if no CNAs were detected since it is estimated from coverage and it is, after all the transformations, continuous-like). Then clonality -- it shows different sub-clones' cancer cell fraction. The biggest number is considered as _purity_ of the tumor. Other numbers are given relatively to all the DNA sequenced, thus, not normalized by purity.

Next line has column names. What they denote:


First three columns of the table show coordinates of the variant.

4th column - _"tumor_CN_change"_ - shows a copy number after correction on percentage of this clone in sequenced tumor mass. Usually this number is the most interesting for the researchers.

5th and 6th - _"major_CN"_ and _"minor_CN"_ shows allelic decomposition of copy-number alteration.

_"tumor_clonality"_ shows to which subclone this particular variant belongs.

_"CN_change"_ is an absolute copy-number change. At first `ClinCNV` finds an absolute copy-number change and then it infers "tumor_CN_change" and "tumor_clonality". This value may also be reported if you don't want to interpret the clonal structure.

_"loglikelihood"_ shows the quality score of particular variant, bigger the score is - more credible is the variant.

_"median_loglikelihood"_ shows the median of log-likelihood. If it is negative - then this variant was caused by several outliers and is not real. It is 0 for LOH since the BAF signal is sparse.

_"number_of_regions"_ is the number of datapoints within the variant (on- and off-target regions). More datapoints usually means more credible variant.

_"major_CN_allele2"_ and _"minor_CN_allele2"_ denotes "the second round of CNAs that probably happened". Always empty when you turn this mode off (step 13). 

_"tumor_clonality_2"_ denotes the percentage of cells that experienced the second round of CNAs. It is **always** smaller than the first Cancer Cell Fraction (well, it is expected).

_"genes"_ field is empty if you have not annotated your `bed` file with genes. 

Next 4 fields (_"ontarget_RD_CI_lower"_ etc) shows the bounds of 95% confidence interval for read depth.

_"Lowmed_tumor_BAF"_ and _"Highmed"_ shows medians of tumor BAFs which are below the median of normal BAFs and above. It is useful for diagnostics of small variants (p-value may be non-significant, but the shift could be seen).

_"BAF_qval_fdr"_ is a q-value for BAFs within the variant. Is expected to be low for allele-imbalanced variants and high for short variants with only couple of SNVs inside or allele-balanced variants (e.g., CN2 of one allele and CN2 of another allele).

_"Overall_qvalue"_ is q-value obtained from merged p-values from coverage and BAFs.







## I do not have time! I have hundreds of samples!

That's understandable. Then you need to run a script to automatically select good samples.

It is located in `helper_scripts` directory and is called `summarize_CNA_calls.py`. You specify two FDR numbers: 1st is the lower border for the additional QC and second is the lower border for kicking samples out.

```
python summarize_CNA_calls.py /folder/to/ClinCNV/results/Somatic /output/folder 0.1 0.5
```

This command will apply additional filtering to the samples with FDR bigger than 0.1 and remove every sample with FDR bigger than 0.5.

Command line output contains lines - sample name and FDR, but if there is a long homozygous deletion - the script will also alert you about this.

The resulting file will contain summary on FDR and ploidy. Check the samples that you think are suspicious manually. It is always useful to run this script without the last parameter (all the samples will be included into the summary file) and then choose the value starting from which you don't accept samples anymore.


# Still have questions?

Ask them at `german dot demidov at medizin dot uni-tuebingen dot de`. We are glad to help you with everything connected to `ClinCNV`!



[BAF_barplot]: images/somatic_barplot1.png "Barplot of deviated BAFs on chromosome arm level"
[BAF_barplot_more]: images/somatic_barplot2.png "Barplot of deviated BAFs on chromosome arm level"
[BAF_barplot_even_more]: images/somatic_barplot3.png "Barplot of deviated BAFs on chromosome arm level"
[BAF_barplot_even_more]: images/somatic_barplot3.png "Barplot of deviated BAFs on chromosome arm level"
[BAF_track]: images/somatic_BAFs_tumor_normal.png "IGV track of BAFs"
[BAF_track_chr]: images/somatic_BAF_chr_level.png "IGV track of BAFs"
[BAF_track_plus_pvals]: images/somatic_BAF_pvalue.png "IGV track of BAFs"
[BAF_track_plus_pvals_norm]: images/somatic_BAF_pvalue_normal.png "IGV track of BAFs"
[IGV_tracks_high_clonality]: images/somatic_IGV_tracks_high_clonality.png "IGV track of copy number"
[IGV_tracks_low_clonality]: images/somatic_IGV_tracks_low_clonality.png "IGV track of copy number"
[IGV_tracks_all]: images/somatic_IGV_tracks_all.png "IGV track of copy number"
[IGV_tracks_chrom]: images/somatic_IGV_tracks_chrom.png "IGV track of copy number"

[stripe_low_clone]: images/stripe_low_clone.png "Heatmap of likelihood landscape"
[stripe_high_clone]: images/stripe_high_clone.png "Heatmap of likelihood landscape"
[ellipsoid_low_clone]: images/ellipsoid_low_clone.png "Heatmap of likelihood landscape"
[ellipsoid_high_clone]: images/ellipsoid_high_clone.png "Heatmap of likelihood landscape"
[strange_pattern]: images/strange_pattern.png "Heatmap of likelihood landscape"
[strange_pattern2]: images/strange_pattern2.png "Heatmap of likelihood landscape"
[barplot_one_clone]: images/barplot_one_clone.png "Barplot of clonal landscape"
[barplot_two_clone]: images/barplot_two_clone.png "Barplot of clonal landscape"
[barplot_multiple_clone]: images/barplot_multiple_clone.png "Barplot of clonal landscape"

[chrom_plot]: ./images/CNAs_plot_other_form.png "Chromosomal plot of CNAs"
[allele_cna_plot]: ./images/CNAs_plot.png "Allele-specific plot of CNAs"
[somatic_2nd_round]: ./images/somatic_2nd_round.png "2nd round of somatic CNAs"
[clincnv_wrong]: ./images/clincnv_wrong.png "ClinCNV wrong"

[results_table]: images/results_table.png "Table of results"