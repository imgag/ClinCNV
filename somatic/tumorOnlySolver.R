





cn_states <- c(2,1)
major_alleles = c(1,1)
minor_alleles = c(1,0)
purities <- c(0,0)


# clones smaller than --minimumClone are not part of the model at all
purity <- seq(from=0.01 * opt$minimumClone, to=1, 0.01 * opt$purityStep)

major_allele_cn = 0:15
minor_allele_cn = 0:2
# --WGD: default state 2/2 instead of 1/1; coverage of a state relative to the 2/2 genome at the same purity
# (see somaticSolver.R); 1/1 becomes a loss, 2/2 is the default state
wgdBaseline = ifelse(opt$WGD, 2, 1)
if (opt$WGD) minor_allele_cn = 0:3

cn_states_tumor_only = c()
actual_major_alleles = c()
actual_minor_alleles = c()

for (pur in purity) {
  for (major in major_allele_cn) {
    for (minor in minor_allele_cn) {
      # without BAF a high-purity homozygous deletion is confused with a heterozygous one,
      # so (0,0) at purity >= 0.8 is only allowed when BAFs are given (removed per sample if no BAF file)
      if (opt$WGD) {
        allowedState = minor < major | (minor == major & major != 2 & (major > 0 | pur < 0.8 | !is.null(opt$bafFolder)))
      } else {
        allowedState = minor < major | (minor == major & (major > 1 | (major == 0 & (pur < 0.8 | !is.null(opt$bafFolder)))))
      }
      if (allowedState) {
        if (minor == 0 & major > 4 * wgdBaseline) next
        actual_major_allele = (1 - pur) + pur * major 
        actual_minor_allele = (1 - pur) + pur * minor 
        actual_major_alleles = c(actual_major_alleles, major)
        actual_minor_alleles = c(actual_minor_alleles, minor)
        
        
        cn_states_tumor_only = c(cn_states_tumor_only, (actual_major_allele + actual_minor_allele) / ifelse(opt$WGD, 1 + pur, 1))
        purities <- c(purities, pur)
      }
    }
  }
}

cn_states_tumor_only = c(cn_states, cn_states_tumor_only)
actual_major_alleles = c(major_alleles, actual_major_alleles)
actual_minor_alleles = c(minor_alleles, actual_minor_alleles)




vect_of_t_likeliks <- fast_dt_list(ncol(coverage.normalised) - 1)
vect_of_norm_likeliks <- fast_dnorm_list()
setwd(opt$folderWithScript)






# find_baseline_level() of tumor-normal mode, without the rest of the somatic helpers in this scope
somaticHelpersForBaseline = new.env()
sys.source(paste0(opt$folderWithScript, "/somatic/helpersSomatic.R"), envir = somaticHelpersForBaseline)

# Baseline of a tumor-only sample from its BAFs, as in tumor-normal mode (determineAllowedChroms +
# find_baseline_level): arms whose heterozygous SNPs keep a BAF of 0.5 are allele-balanced, and the
# lowest cluster of their coverage medians (--shiftToTry) is the diploid baseline. The BAF sites are
# taken as germline SNPs (a panel of common SNPs, e.g. gnomAD AF > 1% for exomes, > 5% for genomes),
# so a site with an alternative allele fraction between 0.05 and 0.95 is a heterozygous one.
# Returns the arms (chr-start-end) or NULL if the BAF file is too small to tell.
tumorOnlyAllowedArms <- function(bafTable, leftBorders, rightBorders, endsOfChroms) {
  freqs = as.numeric(bafTable[,5])
  depths = as.numeric(bafTable[,6])
  keep = which(!is.na(freqs) & !is.na(depths) & depths > max(median(depths, na.rm=T) / 20, 30) & depths < quantile(depths, 0.975, na.rm=T))
  bafTable = bafTable[keep,]; freqs = freqs[keep]; depths = depths[keep]
  heterozygous = freqs > 0.05 & freqs < 0.95
  if (sum(heterozygous) < 100) return(NULL)
  heterozygousAlleleShift = median(freqs[heterozygous & freqs > 0.3 & freqs < 0.7])
  if (is.na(heterozygousAlleleShift)) heterozygousAlleleShift = 0.5
  alt = round(freqs * depths)
  # two-sided binomial p-value of every heterozygous site against the heterozygous BAF
  pLow = pbinom(alt, depths, heterozygousAlleleShift)
  pHigh = pbinom(alt - 1, depths, heterozygousAlleleShift, lower.tail = F)
  pvalues = pmin(1, 2 * pmin(pLow, pHigh))
  autosomal = !bafTable[,1] %in% c("chrX", "chrY", "X", "Y")
  heterozygousRate = sum(heterozygous & autosomal) / max(1, sum(autosomal))

  evaluated = c()
  namesOfChromArms = c()
  for (l in 1:length(leftBorders)) {
    chrom = names(leftBorders)[l]
    if (chrom %in% c("chrX", "chrY")) next
    for (k in 1:2) {
      if (k == 1) {
        rowsFromArm = which(bafTable[,1] == chrom & bafTable[,2] <= as.numeric(leftBorders[[l]]))
        nameOfArm = paste(chrom, 0, leftBorders[[l]], sep="-")
      } else {
        rowsFromArm = which(bafTable[,1] == chrom & bafTable[,2] >= as.numeric(rightBorders[[l]]))
        nameOfArm = paste(chrom, rightBorders[[l]], endsOfChroms[[l]], sep="-")
      }
      hetRows = rowsFromArm[heterozygous[rowsFromArm]]
      if (length(hetRows) > 15) {
        evaluationOfArm = length(which(pvalues[hetRows] < 0.01)) / length(hetRows)
        # a clonal LOH at high purity moves heterozygous sites to (nearly) 0 or 1: too few heterozygous sites
        if (binom.test(length(hetRows), length(rowsFromArm), heterozygousRate, alternative = "less")$p.value < 0.001) {
          evaluationOfArm = 1.0
        }
      } else {
        evaluationOfArm = 1.0
      }
      evaluated = c(evaluated, evaluationOfArm)
      namesOfChromArms = c(namesOfChromArms, nameOfArm)
    }
  }
  # the same choice of arms as in tumor-normal mode (determineAllowedChroms)
  pvalueShift = min(0.05, max(mean(evaluated[evaluated <= 0.05]) + 0.01, 0.011))
  if (is.nan(pvalueShift)) pvalueShift = 0.05
  indicesOfAllowedChroms = which(evaluated <= pvalueShift)
  indicesOfAllowedButNotBestChroms = which(evaluated > pvalueShift & evaluated < sort(evaluated)[6])
  if (length(union(indicesOfAllowedChroms, indicesOfAllowedButNotBestChroms)) < 3) {
    indicesOfAllowedButNotBestChroms = 1:length(evaluated)
  }
  print(paste("Allele-balanced arms by BAF:", length(indicesOfAllowedChroms), "of", length(evaluated),
              "(fraction of heterozygous SNPs with shifted BAF <=", round(pvalueShift, 3), "), plus",
              length(setdiff(indicesOfAllowedButNotBestChroms, indicesOfAllowedChroms)), "next best"))
  namesOfChromArms[union(indicesOfAllowedChroms, indicesOfAllowedButNotBestChroms)]
}

# Lowest median log2 coverage ratio of an autosomal arm with at least minTargets targets
lowestArmMedian <- function(logRatios, bed, leftBorders, rightBorders, endsOfChroms, minTargets = 100) {
  medians = c()
  for (l in 1:length(leftBorders)) {
    chrom = names(leftBorders)[l]
    if (chrom %in% c("chrX", "chrY")) next
    inChrom = bed[,1] == chrom
    for (rows in list(which(inChrom & bed[,3] <= as.numeric(leftBorders[[l]])), which(inChrom & bed[,2] >= as.numeric(rightBorders[[l]])))) {
      if (length(rows) >= minTargets) medians = c(medians, median(logRatios[rows]))
    }
  }
  if (length(medians) == 0) return(NA)
  min(medians)
}

startCoordOfNonInterruptedSegment = 1
shiftsOfCoverage <- c()
colours = colors()[c(30, 114, 518, 148, 93, 456, 459, 552, 256, 652, 373, 68, 6, 600, 414,30, 114, 518, 148, 93, 456, 459, 552, 256, 652, 373, 68, 6, 600, 414)]

folder_name <- paste0(opt$out, "/tumorOnly/")
if (!dir.exists(folder_name)) {
  dir.create(folder_name)
}




covar = F
setwd(opt$out)

setwd(opt$folderWithScript)

positionsInPolymorphic = c()
if (!is.null(polymorphicRegions)) {
  for (chrom in unique(bedFileFiltered[,1])) {
    chromInBed = which(bedFileFiltered[,1] == chrom)
    polymorphicInsideChrom = polymorphicRegions[which(polymorphicRegions[,1] == chrom),]
    for (i in 1:nrow(polymorphicInsideChrom)) {
      whichInsideVariant <- which(as.numeric(bedFileFiltered[chromInBed,2]) >= as.numeric(polymorphicInsideChrom[i,2]) - 500 & as.numeric(bedFileFiltered[chromInBed,3]) <= as.numeric(polymorphicInsideChrom[i,3]) + 500)
      positionsInPolymorphic = c(positionsInPolymorphic, chromInBed[whichInsideVariant])
    }
  }
}
superRecallThreshold = opt$superRecall


medians_of_coverages <- matrix(nrow=0, ncol=ncol(coverage.normalised))
for (chr in 1:22) {
  which_bed_in_chr = which(bedFileFiltered[,1] == paste0("chr", chr))
  medians_of_coverages <- rbind(medians_of_coverages, apply(coverage.normalised[which_bed_in_chr,], 2, median))
}
for (i in 1:ncol(coverage.normalised)) {
  coverage.normalised[,i] = coverage.normalised[,i] / median(medians_of_coverages[,i])
}
if (frameworkOff == "offtargetGermline") { 
  medians_of_coverages_off <- matrix(nrow=0, ncol=ncol(coverage.normalised.off))
  for (chr in 1:22) {
    which_bed_in_chr = which(bedFileFilteredOfftarget[,1] == paste0("chr", chr))
    medians_of_coverages_off <- rbind(medians_of_coverages_off, apply(coverage.normalised.off[which_bed_in_chr,], 2, median))
  }
  for (i in 1:ncol(coverage.normalised.off)) {
    coverage.normalised.off[,i] = coverage.normalised.off[,i] / median(medians_of_coverages_off[,i])
  }
}


print(paste("Calling started", Sys.time()))
for (sam_no in 1:ncol(coverage.normalised)) {
  outputQCFailed = T
  
  sample_name <- colnames(coverage.normalised)[sam_no]
  if (frameworkOff == "offtargetGermline") { 
    if (sample_name %in% colnames(coverage.normalised.off)) {
      sam_no_off = which(colnames(coverage.normalised.off) == sample_name)
    } else {
      sam_no_off = F
    }
  } else {
    sam_no_off = F
  }
  
  if (!is.null(opt$normalSample)) {
    if (!sample_name == opt$normalSample) {
      next
    }
  }
  print(paste("Working with germline sample", sample_name, Sys.time()))
  
  threshold = opt$scoreS
  minimum_length_of_CNV = opt$lengthS
  price_per_tile = 0.1
  main_initial_state <- 1
  
  
  localSds = sdsOfProbes * sdsOfGermlineSamples[sam_no]
  localSds[which(localSds == 0)] = median(localSds)
  sdsForOutput = localSds
  
  if (sam_no_off) {
    localSdsOff = sdsOfProbesOff * sdsOfGermlineSamplesOff[sam_no_off]
    localSdsOff[which(localSdsOff == 0)] = median(localSdsOff)
  }
  
  
  if (!dir.exists(paste0(folder_name, sample_name))) {
    dir.create(paste0(folder_name, sample_name))
  } else {
    if (is.null(opt$reanalyseCohort)) next
  }
  setwd(paste0(folder_name, sample_name))
  
  
  dict_to_output = c()
  
  
  # Diploid baseline as in tumor-normal mode: the lowest cluster of coverage medians of the arms that
  # are allele-balanced by BAF (--shiftToTry for another cluster), or the region of --guideBaseline.
  # Without either, the median of the chromosome medians (above) stays the baseline.
  bafFileForBaseline = paste0(opt$bafFolder, "/", sample_name, ".tsv")
  if (!is.null(opt$guideBaseline) | (!is.null(opt$bafFolder) && file.exists(bafFileForBaseline) && file.info(bafFileForBaseline)$size > 0)) {
    allowedArmsForBaseline = NULL
    if (is.null(opt$guideBaseline)) {
      bafForBaseline = read.table(bafFileForBaseline, stringsAsFactors=F, sep="\t")
      if (!startsWith(as.character(bafForBaseline[1,1]), "chr")) bafForBaseline[,1] = paste0("chr", bafForBaseline[,1])
      allowedArmsForBaseline = tumorOnlyAllowedArms(bafForBaseline, left_borders, right_borders, ends_of_chroms)
    }
    if (!is.null(opt$guideBaseline) | length(allowedArmsForBaseline) > 0) {
      shiftOfCoverage = somaticHelpersForBaseline$find_baseline_level(allowedArmsForBaseline, log2(coverage.normalised[,sam_no]^2 + 10^-10), bedFileFiltered)
      print(paste("Potential shift lines of diploid states", paste(round(shiftOfCoverage, digits=4), collapse="; "), " - if there are more than 1 different shift, you may specify which one you want to choose by putting --shiftToTry flag"))
      if (length(shiftOfCoverage) >= opt$shiftToTry) shiftOfCoverage = shiftOfCoverage[opt$shiftToTry]
      # plausibility: no arm can lie below a clonal 1/0 at purity 1 (log2 ratio -1); if one does, the
      # chosen level is a gain (e.g. 2/2, which is allele-balanced too) and the 1/1 arms were too few
      if (is.null(opt$guideBaseline) && length(shiftOfCoverage) == 1 && !is.na(shiftOfCoverage)) {
        lowestArm = lowestArmMedian(log2(coverage.normalised[,sam_no]^2 + 10^-10), bedFileFiltered, left_borders, right_borders, ends_of_chroms)
        if (!is.na(lowestArm) && lowestArm - shiftOfCoverage < -1.15) {
          print(paste("The baseline from BAF-balanced arms (", round(shiftOfCoverage, 3), ") would put an arm at", round(lowestArm - shiftOfCoverage, 2),
                      "(below a clonal 1/0), so it is probably a balanced gain; the median of the chromosome medians stays the baseline. Use --guideBaseline to set it."))
          shiftOfCoverage = NA
        }
      }
      if (length(shiftOfCoverage) == 1 && !is.na(shiftOfCoverage)) {
        # coverage.normalised is on the square-root scale
        coverage.normalised[,sam_no] = coverage.normalised[,sam_no] / 2^(shiftOfCoverage / 2)
        if (sam_no_off) coverage.normalised.off[,sam_no_off] = coverage.normalised.off[,sam_no_off] / 2^(shiftOfCoverage / 2)
        print(paste("Baseline of", sample_name, "moved by", round(shiftOfCoverage, 4), "(log2 coverage ratio)"))
      } else if (length(shiftOfCoverage) > 1) {
        print("Several shifts of coverage specified! We do not apply any shift of coverage.")
      }
    }
  }

  matrix_of_likeliks_for_FDR <- form_matrix_of_likeliks_one_sample(1, ncol(coverage.normalised), sam_no, localSds, coverage.normalised, sqrt(cn_states_tumor_only / 2))
  
  likeliks_from_baf = NULL
  baf_file = NULL
  # check if the baf file is in the list
  if (!is.null(opt$bafFolder) & file.exists(paste0(opt$bafFolder, "/", sample_name, ".tsv"))) {
    baf_file = read.table(paste0(opt$bafFolder, "/", sample_name, ".tsv"), stringsAsFactors=F, sep="\t")
    baf_file[,5] = as.numeric(baf_file[,5])
    proportion_homozygous_high = c()
    proportion_homozygous_low = c()
    proportion_heterozygous = c(0.48)
    for (chr in unique(baf_file[,1])) {
      if (!chr %in% c("chrX", "chrY")) {
        baf_file_chr = baf_file[which(baf_file[,1] == chr),]
        proportion_homozygous_high <- c(proportion_homozygous_high, 
                                        length(which(baf_file_chr[, 5] > 0.98)) / 
                                          nrow(baf_file_chr))
        
        proportion_homozygous_low <-  c(proportion_homozygous_low, 
                                        length(which(baf_file_chr[, 5] < 0.02)) / 
                                          nrow(baf_file_chr))
        
        proportion_heterozygous <- c(proportion_heterozygous, 
                                     median(baf_file_chr[which(baf_file_chr[, 5] > 0.4 & baf_file_chr[, 5] < 0.6), 5])
        )
      }
    }
    proportion_homozygous_high = median(na.omit(proportion_homozygous_high))
    proportion_homozygous_low = max(median(na.omit(proportion_homozygous_low)), 0.001)
    proportion_heterozygous = median(na.omit(proportion_heterozygous))
    
    
  }
  
  
  if (!is.null(polymorphicRegions)) {
    matrix_of_likeliks_for_FDR[positionsInPolymorphic,] = 0
    matrix_of_likeliks_for_FDR[positionsInPolymorphic,main_initial_state] = 0
  }
  
  fineForTumor = 0.000000001
  matrix_of_likeliks_for_FDR[,which(cn_states_tumor_only %% 1 != 0)] = matrix_of_likeliks_for_FDR[,which(cn_states_tumor_only %% 1 != 0)] + fineForTumor
  matrix_of_likeliks <- matrix_of_likeliks_for_FDR
  
  
  
  if (sam_no_off) {
    matrix_of_likeliks_off = form_matrix_of_likeliks_one_sample(1, ncol(coverage.normalised.off), sam_no_off, localSdsOff, coverage.normalised.off, sqrt(cn_states_tumor_only / 2))
    
    globalBed = rbind(bedFileFiltered, bedFileFilteredOfftarget)
    orderOfBed = order(globalBed[,1], as.numeric(globalBed[,2]))
    globalBed = globalBed[orderOfBed,]
    globalMatrixOfLikeliks = rbind(matrix_of_likeliks, matrix_of_likeliks_off)
    globalMatrixOfLikeliks = globalMatrixOfLikeliks[orderOfBed,]
    
    sdsForOutput = c(localSds, localSdsOff)[orderOfBed]
  } else {
    globalBed = bedFileFiltered
    globalMatrixOfLikeliks = matrix_of_likeliks
    
  }
  
  sizesOfPointsFromLocalSds <- 0.1 / localSds 
  
  
  
  maxIteration = 2
  vectorWithNumberOfOutliers <- c()
  vectorOfZScores = rep(0, nrow(bedFileFiltered))
  vectorOfZScores[which(!bedFileFiltered[,1] %in% c("chrX","chrY"))] <- (coverage.normalised[which(!bedFileFiltered[,1] %in% c("chrX","chrY")),sam_no] - 1) / localSds[which(!bedFileFiltered[,1] %in% c("chrX","chrY"))]
  if (genderOfSamples[sam_no] == "F") {
    vectorOfZScores[which(bedFileFiltered[,1] %in% c("chrX"))] <- (coverage.normalised[which(bedFileFiltered[,1] %in% c("chrX")),sam_no] - 1) / localSds[which(bedFileFiltered[,1] %in% c("chrX"))]
  } else {
    vectorOfZScores[which(bedFileFiltered[,1] %in% c("chrX","chrY"))] <- (coverage.normalised[which(bedFileFiltered[,1] %in% c("chrX","chrY")),sam_no] - sqrt(1/2)) / localSds[which(bedFileFiltered[,1] %in% c("chrX","chrY"))]
  }
  
  
  
  initial_state = main_initial_state
  found_CNVs_total <- matrix(0, nrow=0, ncol=12)
  colnames(found_CNVs_total) <- c("#chr", "start", "end", "CN_change","Purity", "Major allele", "Minor allele", "loglikelihood", "no_of_regions", "length_KB", "potential_AF", "genes")
  
  
  local_cn_states_tumor_only = cn_states_tumor_only
  local_actual_major_alleles = actual_major_alleles
  local_actual_minor_alleles = actual_minor_alleles
  local_purities = purities
  
  if (is.null(baf_file)) {
    statesNotAllowedWithoutBAF = which(actual_major_alleles == 0 & actual_minor_alleles == 0 & purities >= 0.8)
    if (length(statesNotAllowedWithoutBAF) > 0) {
      local_cn_states_tumor_only = local_cn_states_tumor_only[-statesNotAllowedWithoutBAF]
      local_actual_major_alleles = local_actual_major_alleles[-statesNotAllowedWithoutBAF]
      local_actual_minor_alleles = local_actual_minor_alleles[-statesNotAllowedWithoutBAF]
      local_purities = local_purities[-statesNotAllowedWithoutBAF]
      globalMatrixOfLikeliks = globalMatrixOfLikeliks[,-statesNotAllowedWithoutBAF,drop=F]
    }
  }
  
  matrix_of_likeliks_for_purity = matrix(0, nrow=0, ncol=length(local_cn_states_tumor_only))
  
  iterations = 0
  iterations = iterations + 1
  
  while (iterations <= 2) {
    if (iterations == 2 & nrow(matrix_of_likeliks_for_purity) > 0) {
      vector_of_allowed_purities <- c(0, 1)
      winning_purities <- vector_of_allowed_purities
      
      matrix_of_likeliks_for_purity_limited = matrix_of_likeliks_for_purity[, which(local_purities %in% vector_of_allowed_purities), drop=F]
      final_sum <- sum(apply(matrix_of_likeliks_for_purity_limited, 1, min))
      
      putential_purities <- unique(local_purities)
      putential_purities = setdiff(putential_purities, vector_of_allowed_purities)
      
      best_purities = list()
      best_purities_scores = list()
      
      # Row minimum over the columns of each purity value, once; the row minimum over the columns of a set
      # of purities is then the minimum of these (exact). Last column: Inf, for values that are no purity.
      purityValues = unique(local_purities)
      columnsToPurityValues = match(local_purities, purityValues)
      rowMinimumsOfPurities = matrix(Inf, nrow=nrow(matrix_of_likeliks_for_purity), ncol=length(purityValues) + 1)
      for (column in 1:ncol(matrix_of_likeliks_for_purity)) {
        rowMinimumsOfPurities[,columnsToPurityValues[column]] = pmin(rowMinimumsOfPurities[,columnsToPurityValues[column]], matrix_of_likeliks_for_purity[,column])
      }
      purityValueIndex = function(values) {
        indices = match(values, purityValues)
        indices[is.na(indices)] = length(purityValues) + 1
        indices
      }
      rowMinimumsOfAllowed = rowMinimumsOfPurities[,purityValueIndex(vector_of_allowed_purities)[1]]
      for (allowedIndex in purityValueIndex(vector_of_allowed_purities)) {
        rowMinimumsOfAllowed = pmin(rowMinimumsOfAllowed, rowMinimumsOfPurities[,allowedIndex])
      }
      for (num_of_clones in 1:4) {
        min_final_sum_cancer = 10**100
        
        penalty_for_additional_clones = as.numeric(opt$clonePenalty) * num_of_clones
        
        combination_of_purities <- combn(putential_purities, num_of_clones)
        winning_combination = combination_of_purities[,1]
        # Scores of blocks of combinations at once: colSums of the row minimums equals
        # sum(apply(matrix_of_likeliks_for_purity_limited, 1, min)) of the former per-combination loop
        combinationIndices = matrix(purityValueIndex(combination_of_purities), nrow=num_of_clones)
        blockSize = max(1, floor(10**7 / max(1, nrow(matrix_of_likeliks_for_purity))))
        for (blockStart in seq(1, ncol(combination_of_purities), by=blockSize)) {
          combinationsInBlock = blockStart:min(ncol(combination_of_purities), blockStart + blockSize - 1)
          rowMinimumsOfCombinations = matrix(rowMinimumsOfAllowed, nrow=nrow(matrix_of_likeliks_for_purity), ncol=length(combinationsInBlock))
          for (clone in 1:num_of_clones) {
            rowMinimumsOfCombinations = pmin(rowMinimumsOfCombinations, rowMinimumsOfPurities[,combinationIndices[clone, combinationsInBlock],drop=F])
          }
          sumsOfCombinations = colSums(rowMinimumsOfCombinations)
          # the main (largest) tumor clone has to reach --minimumPurity: other combinations are skipped
          mainCloneTooSmall = apply(combination_of_purities[,combinationsInBlock,drop=F], 2, max) < opt$minimumPurity / 100 - 10**-6
          sumsOfCombinations[mainCloneTooSmall] = Inf
          bestInBlock = which.min(sumsOfCombinations)
          if (length(bestInBlock) == 1 && sumsOfCombinations[bestInBlock] < min_final_sum_cancer) {
            best_purities[[num_of_clones]] = c(vector_of_allowed_purities, combination_of_purities[,combinationsInBlock[bestInBlock]])
            min_final_sum_cancer = sumsOfCombinations[bestInBlock]
            best_purities_scores[[num_of_clones]] = min_final_sum_cancer + penalty_for_additional_clones
          }
        }
      }
      
      for (num_of_clones in 1:4) {
        if (length(best_purities_scores) < num_of_clones || is.null(best_purities_scores[[num_of_clones]])) next
        if (best_purities_scores[[num_of_clones]] < final_sum) {
          winning_purities <- best_purities[[num_of_clones]]
          final_sum = best_purities_scores[[num_of_clones]]
        }
      }
      
      globalMatrixOfLikeliks = globalMatrixOfLikeliks[,which(local_purities %in% winning_purities)]
      
      local_cn_states_tumor_only = local_cn_states_tumor_only[which(local_purities %in% winning_purities)]
      local_actual_major_alleles = local_actual_major_alleles[which(local_purities %in% winning_purities)]
      local_actual_minor_alleles = local_actual_minor_alleles[which(local_purities %in% winning_purities)]
      local_purities = local_purities[which(local_purities %in% winning_purities)]
    }

    

    for (l in 1:length(left_borders)) {
      chrom = names(left_borders)[l]
      if (chrom == "chrX" & genderOfSamples[sam_no] == "M") {
        initial_state <- 2
      } else if (chrom == "chrY" & genderOfSamples[sam_no] == "F") {
        next
      } else if (chrom == "chrY" & genderOfSamples[sam_no] == "M") {
        initial_state <- 2
      } else {
        initial_state <- 1
      }
      
      
      if (!is.null(baf_file) & iterations == 1) {
        baf_from_chr = baf_file[which(baf_file[,1] == chrom & baf_file[,6] > 30),, drop=F]
        if (nrow(baf_from_chr) > 0) {
          
          major_allele = (1 - local_purities) * local_actual_major_alleles[initial_state] + local_purities * local_actual_major_alleles
          minor_allele = (1 - local_purities) * local_actual_minor_alleles[initial_state] + local_purities * local_actual_minor_alleles
          # no copies left (homozygous deletion at purity 1): BAF is uninformative, treat it as balanced
          noCopiesLeft = which(major_allele + minor_allele == 0)
          major_allele[noCopiesLeft] = 0.5
          minor_allele[noCopiesLeft] = 0.5
          
          approximation_baf_expected_value = c(major_allele / (major_allele + minor_allele), minor_allele / (major_allele + minor_allele))
          
          approximation_baf_expected_value = c(0.01, 0.99, approximation_baf_expected_value)
          
          approximation_baf_expected_value = unique(round(approximation_baf_expected_value, 2))
          
          
          likeliks_from_baf = matrix(0, nrow = nrow(baf_from_chr), ncol=length(approximation_baf_expected_value))
          
          corrected_for_alignment = proportion_heterozygous * 2 * approximation_baf_expected_value
          corrected_for_alignment[which.min(corrected_for_alignment)] = 0.01
          corrected_for_alignment[which.max(corrected_for_alignment)] = 0.99
          # all SNVs at once (row snv: dbinom(alt reads of snv, depth of snv, corrected_for_alignment))
          likeliks_from_baf[,] = dbinom(rep(round(baf_from_chr[,6] * baf_from_chr[,5]), length(corrected_for_alignment)),
                                        rep(baf_from_chr[,6], length(corrected_for_alignment)),
                                        rep(corrected_for_alignment, each=nrow(baf_from_chr)))
          likeliks_from_baf[likeliks_from_baf < 10**-50] = 10**-50
          
          actual_likeliks_to_add_chr = matrix(0, nrow = nrow(baf_from_chr), ncol=length(local_cn_states_tumor_only))
          
          hom_loglik_high = likeliks_from_baf[,2]
          hom_loglik_low = likeliks_from_baf[,1]
          
          
          for (column in 1:length(local_cn_states_tumor_only)) {
            higher_baf_index = which(approximation_baf_expected_value == round(major_allele[column] / (major_allele[column] + minor_allele[column]), 2))
            lower_baf_index = which(approximation_baf_expected_value == round(minor_allele[column] / (major_allele[column] + minor_allele[column]), 2))
            
            total_probability = (proportion_homozygous_high * hom_loglik_high +
                                   proportion_homozygous_low * hom_loglik_low + 
                                   (1 - proportion_homozygous_high - proportion_homozygous_low) / 2 * likeliks_from_baf[,higher_baf_index] +
                                   (1 - proportion_homozygous_high - proportion_homozygous_low) / 2 * likeliks_from_baf[,lower_baf_index]
            )
            total_probability = -2 * log(total_probability)
            actual_likeliks_to_add_chr[, column] = total_probability
          }
          
          
          if (is.numeric(globalBed[,2]) & is.numeric(globalBed[,3]) & is.numeric(baf_from_chr[,2])) {
            # first region of the chromosome containing the SNV position, for all SNVs at once
            snvPositions = data.frame(chrom, baf_from_chr[,2], baf_from_chr[,2])
            index_to_plus = findClosestBedRegions(snvPositions, globalBed, 0)
            # several SNVs in one region are added one by one in their original order
            snvsToAdd = which(index_to_plus > 0)
            while (length(snvsToAdd) > 0) {
              firstOfRegion = !duplicated(index_to_plus[snvsToAdd])
              snvsNow = snvsToAdd[firstOfRegion]
              globalMatrixOfLikeliks[index_to_plus[snvsNow],] = globalMatrixOfLikeliks[index_to_plus[snvsNow],,drop=F] + actual_likeliks_to_add_chr[snvsNow,,drop=F]
              snvsToAdd = snvsToAdd[!firstOfRegion]
            }
          } else {
            for (snv in 1:nrow(baf_from_chr)) {
              index_to_plus <- which(globalBed[,1] == chrom & globalBed[,2]  <= baf_from_chr[snv,2] & globalBed[,3]  >= baf_from_chr[snv,2])
              if (length(index_to_plus) > 0) {
                globalMatrixOfLikeliks[index_to_plus[1],] = globalMatrixOfLikeliks[index_to_plus[1],] + actual_likeliks_to_add_chr[snv,]
              }
            }
          }
        }
        
      }
      
      
      
      
      
      start = left_borders[[l]]
      end = right_borders[[l]]
      for (k in 1:2) {
        local_cn_states = local_cn_states_tumor_only
        
        
        output_of_plots <-  paste0(folder_name, sample_name)
        which_to_allow <- "NA"
        which_to_allow_ontarget <- "NA"
        startOfChrom = 0
        if (chrom == "chrX" & !is.na(startX)) {
          startOfChrom = startX
        }
        if (chrom == "chrXP") {
          chrom = "chrX"
        }
        if (k == 1) {
          which_to_allow = which(globalBed[,1] == chrom & as.numeric(globalBed[,3]) <= as.numeric(left_borders[[l]]) &  as.numeric(globalBed[,2]) >= startOfChrom)
          which_to_allow_ontarget = which(bedFileFiltered[,1] == chrom & as.numeric(bedFileFiltered[,3]) <= as.numeric(left_borders[[l]]) &  as.numeric(bedFileFiltered[,2]) >= startOfChrom)
        } else {
          which_to_allow = which(globalBed[,1] == chrom & as.numeric(globalBed[,2]) >= as.numeric(right_borders[[l]]) & as.numeric(globalBed[,3]) <= ends_of_chroms[[l]])
          which_to_allow_ontarget = which(bedFileFiltered[,1] == chrom & as.numeric(bedFileFiltered[,2]) >= as.numeric(right_borders[[l]]) & as.numeric(bedFileFiltered[,3]) <= ends_of_chroms[[l]] )
        }
        
        
        toyMatrixOfLikeliks = globalMatrixOfLikeliks[which_to_allow,,drop=F]
        toybedFileFiltered = globalBed[which_to_allow,,drop=F]
        
        copy_numbers_for_penalties = (2 * wgdBaseline + 1) - (local_actual_major_alleles + local_actual_minor_alleles)
        copy_numbers_for_penalties[which(copy_numbers_for_penalties > 0)] = 0
        # the default states (purity 0) are never penalised (their alleles describe the normal cells)
        copy_numbers_for_penalties[which(local_purities == 0)] = 0
        # same as sweep(toyMatrixOfLikeliks, 2, ..., FUN="+")
        toyMatrixOfLikeliks = toyMatrixOfLikeliks + rep(abs(copy_numbers_for_penalties) * opt$penaltyHigherCopyOneSegment, each=nrow(toyMatrixOfLikeliks))
        
        penaltyForHigherCN = opt$penaltyHigherCopy
        copy_numbers_for_penalties = (2 * wgdBaseline + 1) - (local_actual_major_alleles + local_actual_minor_alleles)
        copy_numbers_for_penalties[which(copy_numbers_for_penalties > 0)] = 0
        copy_numbers_for_penalties[which(local_purities == 0)] = 0
        penalties = penaltyForHigherCN * abs(copy_numbers_for_penalties)
        unusualPenalties = opt$penaltyUnusualCN * unusualCopyNumberStates(local_actual_major_alleles, local_actual_minor_alleles, wgdBaseline)
        unusualPenalties[which(local_purities == 0)] = 0
        penalties = penalties + unusualPenalties
        
        found_CNVs <- as.matrix(find_all_CNVs(minimum_length_of_CNV, threshold, price_per_tile, initial_state, toyMatrixOfLikeliks, initial_state, c(), penalties))
        
        
        toySizesOfPointsFromLocalSds = sizesOfPointsFromLocalSds[which_to_allow]
        toyCoverageGermline = coverage.normalised[which_to_allow_ontarget,sam_no]
        toyCoverageGermlineCohort = coverage.normalised[which_to_allow_ontarget,,drop=F]
        
        if (nrow(found_CNVs) > 0 & iterations == 1) {
          for (cnv in 1:nrow(found_CNVs)) {
            if (found_CNVs[cnv,1] < -2 * threshold) {
              likeliks_to_decide = apply(toyMatrixOfLikeliks[found_CNVs[cnv, 2]:found_CNVs[cnv, 3],], 2, sum) + unusualPenalties
              
              matrix_of_likeliks_for_purity = rbind(matrix_of_likeliks_for_purity, likeliks_to_decide)
            }
          }
        }
        
        
        
        
        if (nrow(found_CNVs) > 0 & iterations == 2) {
          alleleFrequency = rep(1 / ncol(coverage.normalised), nrow(found_CNVs))
          for (i in 1:nrow(found_CNVs)) {
            whichOnTarget = which(as.numeric(bedFileFiltered[which_to_allow_ontarget,2]) >= as.numeric(toybedFileFiltered[found_CNVs[i,2],2]) &
                                    as.numeric(bedFileFiltered[which_to_allow_ontarget,3]) <= as.numeric(toybedFileFiltered[found_CNVs[i,3],3])
            )
            cnState = local_cn_states[found_CNVs[i,4]]
            if (chrom %in% c("chrX", "chrY")) {
              allowedSamples <- which(genderOfSamples == genderOfSamples[sam_no])
            } else {
              allowedSamples = 1:ncol(toyCoverageGermlineCohort)
            }
            if (length(whichOnTarget) > 0) {
              mediansOfCoveragesInsideTheCohort <- apply(toyCoverageGermlineCohort[whichOnTarget,allowedSamples,drop=F], 2, median)
              if (cnState < 2) {
                alleleFrequency[i] = length(which(mediansOfCoveragesInsideTheCohort < (1 - (1 - sqrt(1/2)) / 2))) / ncol(coverage.normalised)
              }
              if (cnState > 2) {
                alleleFrequency[i] = length(which(mediansOfCoveragesInsideTheCohort > (1 + (sqrt(3/2) - 1) / 2))) / ncol(coverage.normalised)
              }
            } else {
              alleleFrequency[i] = -1.0
            }
          }
        }
        
        if (!chrom %in% c("chrX", "chrY") & iterations == 2) {
          vectorOfZScoresLocaL = vectorOfZScores[which_to_allow]
          if (length(vectorOfZScoresLocaL) > 10)
            vectorWithNumberOfOutliers = c(vectorWithNumberOfOutliers, 
                                           length(which(vectorOfZScoresLocaL > qnorm(0.975) | vectorOfZScoresLocaL < qnorm(0.025))) / length(vectorOfZScoresLocaL))
        }
        
        ### IGV PLOTTING
        # coverage of all data points (on- and off-target) of this arm, used by the IGV tracks and plotFoundCNVs()
        if (sam_no_off) {
          toyCoverageGermline = c(coverage.normalised[,sam_no], coverage.normalised.off[,sam_no_off])[orderOfBed][which_to_allow]
        }
        if (opt$visulizationIGV & iterations == 2) {
          if(opt$debug) {
            print("START OF IGV PLOTTING")
          }
          
          outputFileNameCNVs <- paste0(folder_name, sample_name, "/", sample_name, "_cnvs.seg")
          outputFileNameDots <- paste0(folder_name, sample_name, "/", sample_name, "_cov.seg")
          # --WGD: IGV tracks show the average copy number over all cells (CN_change of the output)
          igvScale = ifelse(opt$WGD, 1 + max(c(0, local_purities)), 1)
          reverseFunctionUsedToTransform = function(x, chrom) {return(igvScale * (2 * x ** 2))}
          outputSegmentsAndDotsFromListOfCNVs(toybedFileFiltered, found_CNVs, start, end, outputFileNameCNVs, 
                                              outputFileNameDots, sample_name, toyCoverageGermline, reverseFunctionUsedToTransform, local_cn_states * igvScale, sdsForOutput[which_to_allow], outputQCFailed)
          outputQCFailed = F
          if(opt$debug) {
            print("END OF IGV PLOTTING")
          }
        }
        ### END OF IGV PLOTTING
        
        
        
        if (nrow(found_CNVs) > 0 & iterations == 2) {
          # UNCOMMENT FOR PLOTTING!!!
          
          # --WGD: plots show the average copy number of the output (the table keeps the model scale, converted at the end)
          labelsOfStates = local_cn_states
          if (opt$WGD) labelsOfStates = round(local_cn_states * (1 + max(c(0, local_purities))), 2)
          cnvsToWriteOut <- plotFoundCNVs(found_CNVs, toyCoverageGermline, toybedFileFiltered, output_of_plots, chrom, local_cn_states, 
                                          toySizesOfPointsFromLocalSds,alleleFrequency, plottingOfPNGs, labelsOfStates)
          
          vec_of_purities <- local_purities[found_CNVs[,4]]
          vec_of_major_alleles <- local_actual_major_alleles[found_CNVs[,4]]
          vec_of_minor_alleles <- local_actual_minor_alleles[found_CNVs[,4]]

          
          cnvsToWriteOut_tmp = matrix(nrow=nrow(cnvsToWriteOut), ncol=ncol(found_CNVs_total))
          cnvsToWriteOut_tmp[,1:4] = cnvsToWriteOut[,1:4]
          
          cnvsToWriteOut_tmp[,8:ncol(found_CNVs_total)] = cnvsToWriteOut[,5:ncol(cnvsToWriteOut)]
          cnvsToWriteOut_tmp[,5] = vec_of_purities
          cnvsToWriteOut_tmp[,6] = vec_of_major_alleles
          cnvsToWriteOut_tmp[,7] = vec_of_minor_alleles
          
          if (found_CNVs[1,1] != -1000) {
            found_CNVs_total = rbind(found_CNVs_total, cnvsToWriteOut_tmp)
          }
          for (i in 1:nrow(found_CNVs)) {
            
            CNVnamesInside <- unlist(unique(toybedFileFiltered[found_CNVs[i,2]:found_CNVs[i,3],4]))
            if(opt$debug) {
              print(CNVnamesInside)
            }
            
            CNVentry = matrix(c(sample_name, chrom, toybedFileFiltered[found_CNVs[i,2],2], toybedFileFiltered[found_CNVs[i,3],3], 
                                paste(CNVnamesInside, collapse=", "),
                                found_CNVs[i,4] - 1, 
                                found_CNVs[i,5]),
                              nrow=1)
            if(opt$debug) {
              print(CNVentry)
            }
          }
        }
      }
    }
    iterations = iterations + 1
  }
  
  pvaluesForCNVs <- rep(NA, nrow(found_CNVs_total))
  if (nrow(found_CNVs_total) > 0) {
    for (i in 1:nrow(found_CNVs_total)) {
      coordsInBedOn = which(bedFileFiltered[,1] == found_CNVs_total[i,1] & as.numeric(bedFileFiltered[,2]) >= as.numeric(found_CNVs_total[i,2]) & as.numeric(bedFileFiltered[,3]) <= as.numeric(found_CNVs_total[i,3]))
      if (length(coordsInBedOn) > 0) {
        valueOfSample = median(coverage.normalised[coordsInBedOn,sam_no])
        if (!found_CNVs_total[i,1] %in% c("chrX","chrY")) {
          valueOfOthers = apply(coverage.normalised[coordsInBedOn,-sam_no,drop=F],2,median)
        } else {
          valueOfOthers = apply(coverage.normalised[coordsInBedOn,which(genderOfSamples == genderOfSamples[sam_no]),drop=F],2,median)
        }
        sdOfOthers = Qn(valueOfOthers)
        pval = 2 * (pnorm(-abs(valueOfSample - median(valueOfOthers)) / sdOfOthers))
        pvaluesForCNVs[i] = pval
      } else {
        if (sam_no_off > 0) {
          coordsInBedOff = which(bedFileFilteredOfftarget[,1] == found_CNVs_total[i,1] & as.numeric(bedFileFilteredOfftarget[,2]) >= as.numeric(found_CNVs_total[i,2]) & as.numeric(bedFileFilteredOfftarget[,3]) <= as.numeric(found_CNVs_total[i,3]))
          if (length(coordsInBedOff) > 0) {
            valueOfSample = median(coverage.normalised.off[coordsInBedOff,sam_no_off])
            if (!found_CNVs_total[i,1] %in% c("chrX","chrY")) {
              valueOfOthers = apply(coverage.normalised.off[coordsInBedOff,-sam_no,drop=F],2,median)
            } else {
              genderOfThisSample = genderOfSamples[which(names(genderOfSamples) == sample_name)]
              idsOfSameSexSamples = which(colnames(coverage.normalised.off) %in% names(genderOfSamples)[which(genderOfSamples == genderOfThisSample)])
              valueOfOthers = apply(coverage.normalised.off[coordsInBedOff,idsOfSameSexSamples,drop=F],2,median)
            }
          }
        }
        sdOfOthers = Qn(valueOfOthers)
        pval = 2 * (pnorm(-abs(valueOfSample - median(valueOfOthers)) / sdOfOthers))
        pvaluesForCNVs[i] = pval
      }
    }
    pvaluesForCNVs = p.adjust(pvaluesForCNVs, method="fdr")
    found_CNVs_total = cbind(found_CNVs_total, format(round(pvaluesForCNVs, 5), scientific = F))
    colnames(found_CNVs_total)[ncol(found_CNVs_total)] = "qvalue"
  }
  
  
  
  # --WGD: purities as cell fractions and CN_change as the average copy number over all cells
  wgdMainPurity = max(c(0, local_purities))
  if (opt$WGD & nrow(found_CNVs_total) > 0) {
    found_CNVs_total[,4] = round(as.numeric(found_CNVs_total[,4]) * (1 + wgdMainPurity), 3)
    found_CNVs_total[,5] = round(wgdCellFraction(as.numeric(found_CNVs_total[,5]), wgdMainPurity), 3)
  }
  # whole genome duplication evidence (somatic SNVs are read only here, they are never used for calling)
  callsForWGD = NULL
  if (nrow(found_CNVs_total) > 0) {
    callsForWGD = data.frame(chr=found_CNVs_total[,1], start=as.numeric(found_CNVs_total[,2]), end=as.numeric(found_CNVs_total[,3]),
                             major=as.numeric(found_CNVs_total[,6]), minor=as.numeric(found_CNVs_total[,7]),
                             clonality=as.numeric(found_CNVs_total[,5]), stringsAsFactors=F)
  }
  # purity 1 is always part of the tumor-only model (germline CNVs), so it is not the tumor's main clone
  clonesForWGD = unique(local_purities[local_purities > 0 & local_purities < 1])
  if (length(clonesForWGD) == 0) clonesForWGD = 1
  if (opt$WGD) clonesForWGD = wgdCellFraction(clonesForWGD, wgdMainPurity)
  wgdLine = tryCatch(wgdEvidenceLine(readSomaticSNVs(opt$bafFolder, sample_name), callsForWGD, clonesForWGD,
                                     bedFileFiltered, opt$WGD, paste0(sample_name, "_somatic.tsv")),
                     error=function(e) paste("##WGD evidence: NA (error:", conditionMessage(e), ")"))
  print(wgdLine)

  finalPValue = 1.0
  fileToOut <- paste0(folder_name, sample_name, paste0("/", sample_name, "_cnvs.tsv"))
  fileConn<-file(fileToOut)
  writeLines(c(
    paste0("##ANALYSISTYPE=CLINCNV_GERMLINE_SINGLE"), 
    paste0("##", clincnvVersion), 
    paste("##Analysis finished on:", Sys.time()),
    paste("##gender of sample:", genderOfSamples[sam_no], collapse = " "),
    paste("##number of iterations:", iterations, collapse = " "), 
    paste("##quality used at final iteration:", threshold, collapse = " "), 
    paste("##was it outlier after clustering:", outliersByClustering[sam_no], collapse = " "),
    paste("##fraction of outliers:", round(median(vectorWithNumberOfOutliers), digits=3), collapse = " "),
    wgdLine, somaticDenoiseLine), fileConn)
  close(fileConn)
  found_CNVs_total[,10] = (format(as.numeric(found_CNVs_total[,10]), nsmall=3))
  found_CNVs_total[,11] = (format(as.numeric(found_CNVs_total[,11]), nsmall=3))
  found_CNVs_total[which(found_CNVs_total[,1] == "chrXP"),1] = "chrX"
  found_CNVs_total[which(is.na(found_CNVs_total[,12]) | found_CNVs_total[,12] == "na"),12] = "" 
  write.table(found_CNVs_total, file = fileToOut, quote=F, row.names = F, sep="\t", append = T)
}


