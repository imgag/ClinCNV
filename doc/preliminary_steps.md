# Introduction

ClinCNV does not perform low-level analysis and requires files to be prepared in specific formats. This guide will walk you through the data preparation.

We use [`ngs-bits`](https://github.com/imgag/ngs-bits) library for our preliminary preparation procedures which is fairly easy to install and fast. It can be replaced by standard tools such as `samtools`, however we don't provide examples with tools other than `ngs-bits`.

We do not provide *out of the box* solution for files generation since the information about paths to bams and samples pairing and enrichment system is usually stored in different table formats and, e.g., assuming that all the `.bam` files that you want to use for the single analysis (which means samples sequenced with the same enrichment kit, approximately same coverage and better in the same laboratory) will be located in the same folder is not realistic. The same with tumor-normal pairing information - some people use prefixes or suffixes, some not. Instead, we provide the commands that should be used for each sample separately. You may integrate these commands and your table database into your custom scripts. 

For **somatic** framework (tumor-normal pairs and tumor-only) we would recommend to try `ClinCNV` with coverages only first and then add `baf` files. Check the results first, and then, if you see it promising, make the `baf` files with `helper_scripts/baf_extractor.py` as described [below](#b-allele-frequency-for-somatic-framework) and in [baf_extraction.md](baf_extraction.md).


# Files you should have before CNV analysis

We assume that you have `.bam` files. For targeted sequencing you may also have `.bed` file provided by the manufacturer that describes design of your enrichment system. We also assume that you know which reference was used for `.bam` files generation. Files for __hg19__ are already provided, files for other genomes such as __hg38__ or __mm10__ may have to be prepared by yourself.

## ClinCNV's input files 

**Important:** don't mix samples seuqenced with different enrichment kits - coverage patterns are different between them and ClinCNV is not supposed to remove such biases.

Depending on your goal, you may want to extract:

* annotated `bed` files (minimum requirement: GC annotation in the 4th column), off-target `bed` should be generated if off-target reads are used

* on-target read coverage (has to be supported by on-target `.bed` file, annotated with GC content - procedure for annotation will be described below) is **mandatory for all the frameworks**

* off-target read coverage (has to be supported by off-target `.bed` file, generation of such file from on-target `.bed` file will be explained below, also has to be annotated with GC) may be used in all the frameworks, but is mainly beneficial for **somatic**, should not be calculated for WGS sequencing

* B-allele frequency files (for **somatic** framework), made with `helper_scripts/baf_extractor.py` from VCF or BAM files, see [below](#b-allele-frequency-for-somatic-framework)

* text files with comma separated sample IDs where each line contains IDs of child, mother, father _(order is important)_ for **trio** framework

* text files with comma separated sample IDs where each line contains IDs of tumor and normal samples _(order is important)_ for **somatic** framework




## Generation of `.bed` files (on- and off-target)

### .bed file annotation

`ngsbits` has to be installed. GC-annotation is __mandatory__. Annotation with genes is optional.

```
BedAnnotateGC -in $bedFile -out "gcAnnotated."$bedFile -ref reference.fa
```

Optionally, your `.bed` file may be annotated with genes, intersecting with target regions:

```
BedAnnotateGenes -in "gcAnnotated."$bedFile -out "annotated."$bedFile
```


### Targeted sequencing

You should already have on-target `.bed` file. To generate off-target `.bed` file from your on-target file `panel.bed` you need to run following commands (making offset of 400 bp from the sides of targeted regions, window sike of 50KB and removing all regions that are less than 25KB in the end):

```
# Determine offtarget with offset of 400 to the left and to the right of the targeted region
BedExtend -in $bedFile -n 400 | BedMerge -out "extended_"$bedFile
# hg19.bed here is from the previous paragraph
BedSubtract -in hg19.bed -in2 "extended_"$bedFile -out offtarget.bed
# Chunk offtarget into pieces of 50kbps
BedChunk -in offtarget.bed -n 50000 -out offtarget_chunks.bed
# Remove regions <25k
BedShrink -in offtarget_chunks.bed -n 12500 | BedExtend -n 12500 -out "offtarget_chunks_"$bedFile
```


### WGS

For WGS you need to prepare file with chromosomes' starts and ends based on reference genome you've used. Then you can use the same strategy as for off-target `.bed` file generation - we chunk the genome into windows of 1KBs:

```
BedChunk -in startAndEndOfChromosomes.bed -n 1000 -out chunks.bed
```

You may not care about centromeric regions - they will be excluded by `ClinCNV`. 1000bp is OK for 30x and more coverage (for 40x you can go for 500bp) which means CNV length of 3KB-1.5KB. But for shallow WGS you should choose 5000 or 10000 bp (0.1x would require 10KB, 5x may go up to 5KB). In theory, `ClinCNV` can work with shallow genomes summarized in 1KB windows, but it may be less accurate.

A rule of thumb for CNV detection resolution with `ClinCNV` - the smallest CNV you may try to detect should contain 3 windows, mainly because the windows on the left and on the right can be partially affected by CNVs so you need to have at least one "central" window to be able to genotype variant. (Imagine: you have a copy number 4 variant that affect only 2 neighboring windows and only partially - you may see a copy number 3 in the end, depicted below)

```
Variant:
__________^^^^^^^^^^___________
2222222222444444444422222222222

What normalised coverage indicates in our windows:
_______|_______|_______|_______
   2       3       3       2   
```

Windows may be __overlapping__, but better less than 50%. `ClinCNV` corrects for the correlation between adjacent windows coverages.



## Calculation of read coverage (both on- and off- target)

Let's say you want to calculate read coverage, using `.bed` file with path specified with `bed_file`, `.bam` file specified with `BAM` variable and sample name `output`. This command has to be executed (assuming you have `ngs-bits` installed and `PATH` variable is modified accordingly):

```BedCoverage -bam $BAM -in $bed_file -min_mapq 5 -decimals 4 > $output".cov"```

Please keep files that you obtain from normals/tumors or on-target/off-target or of course different sequencing kits in separate folders - you will need to merge this files later!

**MANDATORY MERGING**

Then you need to **merge** your ".cov" files into one table. To do this, you can use script `mergeFilesFromFolder.R` script provided with `ClinCNV` using `input_folder` and `output_folder` as variables to keep your absolute paths:

```Rscript mergeFilesFromFolder.R -i $input_folder -o $output_folder```



## B-allele frequency for Somatic framework

B-allele frequencies (BAFs) are measured at SNVs that are heterozygous in the normal sample (tumor-normal), or at a panel of common germline SNPs (tumor-only). The format of a `baf` file is (no header, file extension `.tsv`, file named after the sample):

```
chrI[char, "chr" is a prefix] \t startCoord[int] \t endCoord[int] \t uniqueID[char, can be used as chrom + coord merged] \t frequencyOfAltAllele[real from 0 to 1] \t coverageDepthOfThisPosition[int] \n
```

`helper_scripts/baf_extractor.py` writes these files from the VCF of any common variant caller (it finds the allele counts in `AD`, `RO`/`AO`, Strelka2 tier counts, `DP4`, `AF` x `DP` and other fields), counts the tumor straight from its BAM if you like, and writes an IGV track for every BAF file:

```
# tumor-normal
python3 baf_extractor.py pair --normal-vcf Normal1.vcf.gz --tumor-bam Tumor1.bam \
    --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv
# tumor-only, with a panel of common SNPs built once from gnomAD (next paragraph)
python3 baf_extractor.py tumor-only --panel panels/common_snps_af0.01_GRCh38.tsv.gz --bed targets.bed \
    --tumor-bam Tumor1.bam --out bafs/Tumor1.tsv
```

For tumor-only, the panel of common germline SNPs is built once per genome build. `helper_scripts/build_snp_panels.sh` streams GATK's af-only-gnomad sites VCFs (gnomAD allele frequencies for hg19 and GRCh38) and keeps biallelic SNVs with population AF >= 0.01:

```
helper_scripts/build_snp_panels.sh panels    # writes panels/common_snps_af0.01_hg19.tsv.gz and ..._GRCh38.tsv.gz
```

All modes, the supported callers, how to use somatic VCFs and how to build the hg19 and GRCh38 panels are described in [baf_extraction.md](baf_extraction.md).

With [ngs-bits](https://github.com/imgag/ngs-bits) you can also annotate the normal's VCF with the read counts of each BAM (do this for both tumor and normal):

```
VariantAnnotateFrequency -in $normalSample.vcf -bam $sample.bam -out $sample.annotated.tsv -depth
grep "^[^#]" $sample.annotated.tsv | awk -F'\t' '(length($4) == 1) && (length($5) == 1) {print $1 "\t" $2 "\t" $3 "\t" $1 "_" $2 "\t" $(NF-1) "\t" $NF}' > $sample.tsv
```

We put all the `baf` files into a separate folder (mixing tumor and normal together). This folder should be kept in a private storage and may be removed after the analysis finished.




## Text files with sample IDs

Due to variability of data storage formats we can not suggest you a single recipy on how to get files with sample IDs. But in the end the files you should get need to look like:

**Trios:**

```
Mother_ID1,Fater_ID1,Kid_ID1
Mother_ID2,Fater_ID2,Kid_ID2
etc
```

**Normal-Tumor pairs:**
```
Tumor_ID1,Normal_ID1
Tumor_ID1,Normal_ID2
etc
```

"Mother_ID1" is just an example, it can be anything (better without special characters such as `#`). If you have sequenced multiple tumor probes and only one normal per one sample, specify it as it is. Main condition is: *those IDs has to be presented in the file with coverages with exactly same names.*



