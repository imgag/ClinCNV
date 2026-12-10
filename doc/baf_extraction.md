# B-allele frequency (BAF) files

ClinCNV uses B-allele frequencies in somatic mode (tumor-normal and tumor-only).

**You don't have to make BAF files yourself.** Copy or link the VCF or gVCF of each sample into the folder you give as `--bafFolder`, named after the sample, and ClinCNV makes the BAF files when it starts:

```
/path/to/bafs/
    Normal1.vcf.gz
    Tumor1_germline.g.vcf.gz
```

That's all; the naming rule and what is run are in [VCFs in the BAF folder](#vcfs-in-the-baf-folder). The rest of this page is for making the files by hand, e.g. with tumor counts from the BAM or a common-SNP panel for tumor-only.

[`helper_scripts/baf_extractor.py`](../helper_scripts/baf_extractor.py) writes them from the VCF files of any common variant caller, and optionally from BAM/CRAM files. It needs Python 3 only; counting reads in BAM/CRAM files needs [pysam](https://pysam.readthedocs.io) (`pip install pysam`).

## Output

One file per sample, named after the sample as it appears in the coverage tables and the pairs file (`TumorSample1.tsv`). No header:

```
chr1    2488153 2488153 chr1_2488153    0.4913  289
```

Columns: chromosome (always with the `chr` prefix), position, position, id, alternative allele fraction, depth (reference + alternative reads). Put the files of tumors and normals into one folder and give it to ClinCNV with `--bafFolder`.

Next to every BAF file the script writes an IGV track `<sample>_baf.igv` (BAF as points between 0 and 1; normals green, tumors red). Turn it off with `--no-igv`. ClinCNV reads only the `.tsv` files, so the tracks can stay in the BAF folder.

## VCFs in the BAF folder

Drop the VCFs into the BAF folder and ClinCNV runs the script itself. In tumor-normal and tumor-only mode, every sample that has no `<sample>.tsv` in `--bafFolder` is looked up there as a VCF: `<sample><suffix>` plus `.vcf`, `.vcf.gz`, `.gvcf`, `.gvcf.gz`, `.g.vcf` or `.g.vcf.gz` (any case). The suffix may be empty or start with `.`, `_` or `-`, so `Tumor1.vcf.gz`, `Tumor1_germline.vcf.gz` and `Tumor1.hc.g.vcf.gz` all belong to `Tumor1`. A file that also fits a longer sample name of the cohort belongs to that sample (`Sample1_T.vcf` is the tumor `Sample1_T`, not `Sample1`); if several files fit, the shortest name wins and the choice is printed.

| what is there | what ClinCNV runs |
|---|---|
| tumor-normal pair, VCFs of both | `pair --normal-vcf ... --tumor-vcf ...` (sites heterozygous in the normal; the tumor VCF must report these sites, which a gVCF or joint genotyping does) |
| only one VCF of a pair | `vcf` mode for that sample (heterozygous SNVs for the normal, `--all-genotypes` for the tumor) |
| tumor-only sample | `vcf --all-genotypes` (tumor-only also uses homozygous sites) |
| no `.tsv` and no VCF | nothing: the sample is analysed from coverage only |

The new `<sample>.tsv` (and its IGV track) is written into the BAF folder with the default filters, so the next run reads it directly; a BAF file that is already there is never replaced. If the script fails (no `python3`, an unreadable VCF), the error is printed and the sample is analysed without BAFs. With multi-sample VCFs, or to change filters, use a BAM, or a panel for tumor-only, run the script yourself as described below. The jobs run in parallel with `--numberOfThreads`.

## Allele counts from any VCF

The script looks for the read counts of the chosen sample in this order and uses the first that is there:

| fields | callers |
|---|---|
| `AD` (ref,alt) | GATK HaplotypeCaller, Mutect2, DeepVariant, Strelka2 germline, bcftools (`-a AD`), Octopus |
| `RD` + `AD` (alt only) | VarScan2 |
| `RO` / `AO` | FreeBayes |
| `AU`,`CU`,`GU`,`TU` (tier 1) | Strelka2 somatic SNVs |
| `ADF` + `ADR`, `DP4` | bcftools / samtools mpileup |
| `NR` / `NV` | Platypus |
| `AF`, `VAF` or `FREQ` x `DP` | Mutect2, DeepVariant, VarScan2 and others that write only a fraction |

For single-sample VCFs the INFO fields `DP4`, `RO`/`AO` and `DP` are used as well. INFO `AF` is never used, because in most VCFs it is the genotype frequency (0.5 for any heterozygous call), not the read fraction. If your caller writes the counts under other names, give them with `--ref-count-field`, `--alt-count-field`, or `--vaf-field` with `--depth-field`.

Only biallelic SNVs are used (indels and multi-allelic sites are skipped). gVCF `<NON_REF>`/`<*>` alleles are ignored, chromosome names with and without `chr` match each other, and plain or gzip/bgzip-compressed files are read.

Heterozygous sites are taken from `GT`; for VCFs without a `GT` (Strelka2 somatic) a site counts as heterozygous when its allele fraction is between `--het-min` and `--het-max` (0.1 and 0.9). ClinCNV runs its own, stricter heterozygosity test on the normal BAF, so this only needs to be a rough pre-filter.

Filters: `--min-qual` (QUAL of the variants that define the sites, default 20, `.` passes), `--pass-only`, `--min-depth` (every written sample, default 10). For BAM counting: `--min-mapq 20`, `--min-baseq 20`; duplicates, secondary, supplementary and QC-failed reads are ignored. Give `--reference` for CRAM.

In a multi-sample VCF choose the column with `--sample`, `--normal-sample`, `--tumor-sample`. Without them the script uses Mutect2's `##normal_sample=`/`##tumor_sample=` header lines, a column called `NORMAL`/`TUMOR` (Strelka2, VarScan2), or the only sample.

## Tumor-normal

The sites are the heterozygous SNVs of the normal; both files are written at the same sites.

```
# tumor counts straight from the tumor BAM (recommended)
python3 baf_extractor.py pair --normal-vcf Normal1.vcf.gz --tumor-bam Tumor1.bam \
    --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv

# or from a VCF that has the tumor's counts at the normal's sites
python3 baf_extractor.py pair --normal-vcf Normal1.vcf.gz --tumor-vcf Tumor1.vcf.gz \
    --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv

# one multi-sample VCF (Mutect2, Strelka2, VarScan2 somatic, joint calling)
python3 baf_extractor.py pair --normal-vcf pair.vcf.gz --tumor-vcf pair.vcf.gz \
    --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv
```

`--normal-bam` counts the normal from its BAM too, for normal VCFs without usable counts.

**About somatic VCFs.** A somatic caller reports the variants that differ between tumor and normal, so a purely somatic VCF (Mutect2 by default, Strelka2) has almost none of the normal's heterozygous germline SNVs. The tumor BAF then comes out nearly empty, and the script warns when fewer than half of the normal's heterozygous sites have tumor counts. The tumor BAM is the robust source. If you have only VCFs, use a VCF that genotypes the germline sites in the tumor: germline calling on the tumor (HaplotypeCaller, DeepVariant, FreeBayes), joint calling of tumor and normal, Mutect2 with `--genotype-germline-sites true`, or VarScan2 `somatic` (it reports germline sites too). Sites the tumor VCF reports as reference-only (`ALT` `.`) count as 0 alternative reads.

## Tumor-only

Without a matched normal, BAFs are measured at the sites of a panel of common germline SNPs. Most of these are homozygous in any one person; ClinCNV's tumor-only model expects that (it estimates the share of homozygous sites from the file), so all covered panel sites are written, whatever their genotype.

```
python3 baf_extractor.py tumor-only --panel common_snps_GRCh38.tsv.gz --tumor-bam Tumor1.bam --out bafs/Tumor1.tsv
```

With a genome-wide panel, add `--bed targets.bed` (and `--padding`, default 100 bp) to use only the panel SNVs in your target regions.

`--tumor-vcf` works too, but a VCF only has the sites the caller reported, so homozygous-reference sites are usually missing; a gVCF or a VCF genotyped at the panel sites (for example `bcftools mpileup -T panel_sites`) avoids that. The BAM is the better input.

### Building the panels

Recommended source: the **af-only-gnomad** sites VCFs of the GATK somatic resource bundle. They hold the gnomAD (v2, exomes and genomes) allele frequency of every variant and exist for both builds, so the hg19 and GRCh38 panels come from the same data:

| build | file | size |
|---|---|---|
| GRCh38 | `https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz` | 3.2 GB |
| hg19 / GRCh37 | `https://storage.googleapis.com/gatk-best-practices/somatic-b37/af-only-gnomad.raw.sites.vcf` | 14 GB, uncompressed |

(`gs://gatk-best-practices/...` with gsutil.) The b37 file names chromosomes `1`, `2`, ...; the panel is written with `chr1`, `chr2`, ... like hg19 (coordinates of chr1-22, X and Y are the same in b37 and hg19).

The quickest way is [`helper_scripts/build_snp_panels.sh`](../helper_scripts/build_snp_panels.sh), which builds both panels in parallel (about 10 minutes on a fast connection) and stores nothing large:

```
helper_scripts/build_snp_panels.sh panels                            # genome-wide, AF >= 0.01
helper_scripts/build_snp_panels.sh panels 0.05                       # other minimum AF
helper_scripts/build_snp_panels.sh panels 0.01 hg19.bed GRCh38.bed   # only your targets
```

It writes `panels/common_snps_af<MIN_AF>_hg19.tsv.gz` and `panels/common_snps_af<MIN_AF>_GRCh38.tsv.gz`. The same with `build-panel` directly, streaming the files:

```
curl -s https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz \
  | python3 baf_extractor.py build-panel --vcf - --min-af 0.01 --bed targets.bed --out common_snps_GRCh38.tsv.gz
curl -s https://storage.googleapis.com/gatk-best-practices/somatic-b37/af-only-gnomad.raw.sites.vcf \
  | python3 baf_extractor.py build-panel --vcf - --min-af 0.01 --bed targets.bed --out common_snps_hg19.tsv.gz
```

`build-panel` keeps biallelic SNVs on chr1-22, X and Y (`--all-contigs` for the rest) with FILTER `PASS` (`--keep-filtered` to keep all) and population AF between `--min-af` and `--max-af`. SNVs at multi-allelic positions are dropped. With `--bed` (and `--padding`, default 100 bp) only SNVs in your target regions are kept; for panels and exomes do that, a genome-wide panel at AF >= 0.01 has about 11-12 million SNVs per build (af-only-gnomad has no chrY sites). A site with population AF p is heterozygous in about 2p(1-p) of people, so an AF 0.01 site is informative in 2% of samples: for genomes, `--min-af 0.05` or `0.1` gives a much smaller panel with almost the same number of heterozygous sites per sample. The output is a TSV (`chr pos ref alt af`); `tumor-only --panel` also accepts any sites VCF.

Other sources work with the same command: gnomAD v4 sites VCFs (GRCh38 only, per chromosome, much larger), the 1000 Genomes Project (phase 3 for GRCh37, the 30x NYGC call set for GRCh38; INFO `AF`), or dbSNP VCFs with the `CAF` field (`--af-field CAF`). For a quick start, GATK's `small_exac_common_3` files (same bucket, `somatic-hg38/small_exac_common_3.hg38.vcf.gz` and `somatic-b37/small_exac_common_3.vcf`) are ready-made exome panels of ~60,000 SNVs with AF 0.05-0.5 and can be given to `--panel` directly.

## Somatic SNVs for the WGD score

`pair` and `tumor-only` take `--somatic-vcf` with the somatic SNV calls of the tumor (Mutect2 after FilterMutectCalls, Strelka2, VarScan2 somatic, ...). They are written to a separate file `<tumor>_somatic.tsv` next to `<tumor>.tsv`, in the same 6 columns:

```
python3 baf_extractor.py pair --normal-vcf Normal1.vcf.gz --tumor-bam Tumor1.bam \
    --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv --somatic-vcf Tumor1.somatic.vcf.gz
# writes bafs/Normal1.tsv, bafs/Tumor1.tsv and bafs/Tumor1_somatic.tsv
```

ClinCNV reads `<TumorID>_somatic.tsv` only for the whole genome duplication score in the `##WGD evidence` header line ([somatic_CNA_analysis.md](somatic_CNA_analysis.md#whole-genome-duplication)), never for calling; the BAF file used for calling is the same with or without `--somatic-vcf`. Only biallelic SNVs that PASS are written (`--somatic-keep-filtered` writes all), and in `pair` mode SNVs at heterozygous germline sites of the normal are skipped. The counts come from `--tumor-bam` when given, else from the tumor column of the somatic VCF (`--somatic-sample`, default `--tumor-sample`, Mutect2's `##tumor_sample`, a column called TUMOR, or the only column). `--somatic-out` sets another file name. Somatic calls should be free of germline variants: in tumor-only mode use a panel of normals and a population filter.

## Single sample

```
python3 baf_extractor.py vcf --vcf Normal1.vcf.gz --out bafs/Normal1.tsv
```

writes the heterozygous SNVs of one sample (`--all-genotypes` for all SNVs). The 1.x call `baf_extractor.py input.vcf output.tsv minQual` still works and runs this mode; its output is now the final ClinCNV format, the `awk` step of 1.x is no longer needed.

## Tests

`python3 helper_scripts/test_baf_extractor.py` checks the count parsing for each caller format, the modes and the panel builder (BAM tests are skipped without pysam).
