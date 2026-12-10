# Changelog

## 2.0.0 (2026-12-09)

Developed by German Demidov together with Claude (an AI model by Anthropic), starting from ClinCNV 1.20.0. Input files and the command line are compatible with 1.x. Somatic defaults changed, so somatic results differ from 1.x; germline results are the same except where `--superRecall` is used.

### Runtime and compatibility

- R 4.x support: fixed `if()` conditions on vectors (errors since R 4.2) in the BAF reading and the length-based normalisation, the R version check, Rcpp detection and the stringsAsFactors default of R 4.0.
- Exit with status 1 on input errors.
- `--visulizationIGV` now turns the IGV tracks off as documented (before, the flag had no effect).
- `--numberOfThreads`: germline samples are called in parallel (one forked process per sample) and the cohort-wide steps use parallel workers. If workers can not be started or a worker fails, the run continues sequentially. Sequential and parallel results are identical.
- Germline calling about 6x faster on one thread (README example: 15 min -> 2.5 min, 1.2 min with 4 threads), identical output.
- Somatic calling about 10x faster (BAF likelihoods, clone search, segment scoring), identical output. Optional C++ code via `Rcpp`, with an R fallback when Rcpp or a compiler is missing.

### Somatic calling (changes results)

- A tumor may consist of a single clone (1.x always reported at least two).
- BAF likelihood of balanced states (1/1, 2/2) is no longer halved; this removed most false low-clonality LOH and allelic-imbalance calls (target precision 0.835 -> 0.993 on 40 simulated pairs together with the other fixes).
- Purity likelihoods of the second round of CNAs no longer overwrite each other.
- New `--minimumClone` (default 0.15, raw cell fraction); `--minimumPurity` now applies to the main clone and defaults to 20%. Both accept a fraction or a percent.
- New defaults tuned on simulated data: `--clonePenalty` 100 (was 300), `--penaltyHigherCopyOneSegment` 0.003 (was 0.01), `--clonalityForChecking` 0.3 (was 0.4).
- New `--penaltyUnusualCN` (default 100, per CNA): prior penalty for allele-specific states that need two independent events (both alleles changed, except 0/0, 2/0, 2/2; e.g. 3/2, 4/3, 3/3, 3/0). Used in segmentation and in the clone search, tumor-normal and tumor-only. One-allele amplifications (n/1) are not penalised.
- `--penaltyHigherCopy` and `--penaltyHigherCopyOneSegment` replace the misspelled `--pnealtyHigherCopy*`, which still work as aliases.
- Tumor-only: correct expected BAF on male chrX/chrY; homozygous deletions at purity >= 0.8 allowed when the sample has BAF data; BAF expectation for regions without copies left; q-values compared on the CNV's own chromosome.
- BAF heterozygosity test uses each SNV's own overdispersion factor.
- Off-target data: fixed crashes in tumor-only (no filtered bin) and tumor-normal (chromosomes without off-target bins); the low-coverage filter now uses the off-target bed, the systematically-low-coverage filter is computed on off-target data, and germline/tumor-only off-target coverage is no longer divided by on-target medians.
- `predictWholeGenomeEvent`: columns 2..n are used instead of 2:1.

### Germline

- `--superRecall` restarts from its given value for every sample instead of carrying a raised threshold over to later samples.

### BAF extraction (`helper_scripts/baf_extractor.py`)

- Reads VCFs of any common caller: allele counts from `AD`, VarScan2 `RD`/`AD`, FreeBayes `RO`/`AO`, Strelka2 somatic tier-1 base counts, bcftools `ADF`/`ADR`/`DP4`, Platypus `NR`/`NV`, or `AF`/`VAF`/`FREQ` x `DP`; user-defined fields with `--ref-count-field`/`--alt-count-field`/`--vaf-field`/`--depth-field`. 1.x needed `DP`, `GT` and `AO` or `AF`.
- New modes: `pair` (tumor-normal BAF files at the normal's heterozygous SNVs, tumor counts from a VCF, a multi-sample VCF or the BAM), `tumor-only` (BAF at a panel of common SNPs, from the BAM or a VCF), `build-panel` (common biallelic SNVs from a population sites VCF such as GATK's af-only-gnomad, optionally restricted to a BED). BAM/CRAM counting needs pysam.
- Writes the final 6-column ClinCNV format (the 1.x output needed an `awk` step) and an IGV track `<sample>_baf.igv` for every BAF file. The 1.x call `baf_extractor.py in.vcf out.tsv minQual` still works.
- `helper_scripts/build_snp_panels.sh` builds the hg19 and GRCh38 common-SNP panels for tumor-only in one command, streaming GATK's af-only-gnomad files.
- Manual: [doc/baf_extraction.md](doc/baf_extraction.md); tests: `helper_scripts/test_baf_extractor.py`.

### Testing and documentation

- `helper_scripts/simulate_cohorts.py`, `compare_simulation.py` and `benchmark_report.py`: synthetic cohorts with a known truth, truth comparison and a benchmark report ([doc/simulation_testing.md](doc/simulation_testing.md), [doc/benchmark](doc/benchmark/README.md)).
- Unused and unreachable code removed.
- README and manuals rewritten for 2.0.0.

## 1.x

See the history of the original repository, [imgag/ClinCNV](https://github.com/imgag/ClinCNV).
