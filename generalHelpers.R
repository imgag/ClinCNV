

# Allele-specific states that need two independent events from 1/1: both alleles changed,
# except the single-event states 0/0 (homozygous deletion), 2/0 (copy-neutral LOH) and 2/2 (balanced gain).
# n/1 (one allele amplified, any amplitude) and 1/0 are single events and never unusual.
unusualCopyNumberStates <- function(major, minor, baseline = 1) {
  # baseline: copies of each allele in the tumor's default state (1 diploid, 2 with --WGD)
  hi = pmax(major, minor)
  lo = pmin(major, minor)
  bothChanged = (hi != baseline) & (lo != baseline)
  singleEvent = (hi == 0 & lo == 0) | (hi == 2 * baseline & lo == 0) | (hi == 2 * baseline & lo == 2 * baseline)
  bothChanged & !singleEvent
}

checkBedAndCoverageValidity <- function(bedFile, coverageTable) {
  if (nrow(bedFile) != nrow(coverageTable) | length(which(! (bedFile[,1] %in% coverageTable[,1] & round(bedFile[,2]) %in% round(coverageTable[,2])) )) > 0) {
    print("ERROR: your file with normal coverages have different amount of rows with bed file or coordinates are not matching. It is most probably a technical mistake. Check the input. List of regions not presented:")
    for (j in which(! (bedFile[,1] %in% coverageTable[,1] & round(bedFile[,2]) %in% round(coverageTable[,2])) )) {
      print(bedFile[j,])
    }
    return(F)
  }
  return(T)
}

### PARALLEL EXECUTION
# ClinCNV runs its bottlenecks in parallel on a FORK cluster (Linux / macOS). The cluster
# object is kept in the global variable `cl`; cl = NULL means "run sequentially". Every
# parallel call site goes through the helpers below, so when the cluster can not be started
# (Windows, fork not allowed, resource limits, --numberOfThreads 1) or a parallel call
# fails at run time, ClinCNV falls back to sequential execution with identical results.

startParallelBackend <- function(requestedThreads) {
  availableCores = tryCatch(parallel::detectCores(), error = function(e) NA)
  if (is.na(availableCores)) availableCores = 1
  numberOfWorkers = min(availableCores - 1, as.numeric(requestedThreads))
  if (is.na(numberOfWorkers) || numberOfWorkers <= 1) {
    print("Running sequentially (use --numberOfThreads N with N > 1 to run in parallel).")
    foreach::registerDoSEQ()
    return(NULL)
  }
  if (.Platform$OS.type != "unix") {
    print("Parallel execution needs fork() which is not available on this system. Running sequentially.")
    foreach::registerDoSEQ()
    return(NULL)
  }
  clusterLocal = tryCatch(parallel::makeCluster(numberOfWorkers, type = "FORK", outfile = ""),
                          error = function(e) {
                            print(paste("Could not start a cluster of", numberOfWorkers, "workers:", conditionMessage(e)))
                            NULL
                          })
  if (is.null(clusterLocal)) {
    print("Falling back to sequential execution.")
    foreach::registerDoSEQ()
    return(NULL)
  }
  doParallel::registerDoParallel(clusterLocal)
  print(paste("Cluster allocated with", numberOfWorkers, "workers."))
  return(clusterLocal)
}

stopParallelBackend <- function() {
  if (!is.null(cl)) {
    try(parallel::stopCluster(cl), silent = TRUE)
  }
  cl <<- NULL
  foreach::registerDoSEQ()
}

fallBackToSequential <- function(e) {
  print(paste("Parallel execution failed:", conditionMessage(e)))
  print("Stopping the cluster and continuing sequentially.")
  stopParallelBackend()
}

# apply() that uses the cluster when there is one
parallelApply <- function(X, MARGIN, FUN, ...) {
  if (!is.null(cl)) {
    result = tryCatch(parallel::parApply(cl, X, MARGIN, FUN, ...), error = function(e) {fallBackToSequential(e); NULL})
    if (!is.null(result)) return(result)
  }
  apply(X, MARGIN, FUN, ...)
}

# lapply() over independent jobs (e.g. samples). With a cluster, every job runs in a freshly
# forked process (parallel::mclapply), so it sees all objects that exist at call time (the
# long-lived cluster workers were forked at start-up and do not). Inside a job everything
# runs sequentially. FUN must return a non-NULL value; jobs that fail in a forked process
# (error or killed worker, e.g. out of memory) are re-run sequentially, after calling
# beforeRetry(x) so that partial output can be cleaned up.
parallelLapply <- function(X, FUN, beforeRetry = NULL) {
  result = vector("list", length(X))
  ranInParallel = !is.null(cl) && length(X) > 1
  if (ranInParallel) {
    runInFork <- function(x) {
      cl <<- NULL
      foreach::registerDoSEQ()
      FUN(x)
    }
    result = tryCatch(parallel::mclapply(X, runInFork, mc.cores = length(cl), mc.preschedule = FALSE),
                      error = function(e) {fallBackToSequential(e); vector("list", length(X))})
  }
  for (i in seq_along(X)) {
    if (is.null(result[[i]]) || inherits(result[[i]], "try-error")) {
      if (ranInParallel) {
        print(paste("Parallel job", i, "failed, running it again sequentially.", if (inherits(result[[i]], "try-error")) as.character(result[[i]]) else ""))
        if (!is.null(beforeRetry)) beforeRetry(X[[i]])
      }
      result[[i]] = FUN(X[[i]])
    }
  }
  result
}


startsWith <- function(x, prefix) {
  if (length(x) > 1) {
    elem = x[1]
    if ((substring(elem, 1, nchar(prefix)) == prefix)) {
        return(T)
    } else {
    return(F)
  }
  } else {
  if (substring(x, 1, nchar(prefix)) == prefix) {
    return(T)
  } else {
    return(F)
  }
}
}



ReadFileFast <- function(fileName, header=T) {
  if (header) {
    colnames <- strsplit(readLines(fileName, n=1), "\t")[[1]]
    setnames(localDf <- as.data.frame(fread(fileName, skip=1, header=F, stringsAsFactors = F, sep="\t")), colnames)
  } else {
    localDf <- as.data.frame(fread(fileName, header=F, stringsAsFactors = F, sep="\t"))
  }
  return(localDf)
}

fast_dt_list <- function(degreesOfFreedom) {
  values <- seq(from = 0.0, to = 10000.0, by=1)
  vect_of_t_likeliks <- dt(values / 1000, df=degreesOfFreedom)
  return((vect_of_t_likeliks))
}


return_likelik <- function(x) {
  x = as.vector(x)
  x = round(abs(x * 1000))
  x[which(x < 1)] = 1
  x = replace(x, which(x >= length(vect_of_norm_likeliks)), length(vect_of_norm_likeliks) - 1)
  return(vect_of_norm_likeliks[x])
}


fast_dnorm_list <- function() {
  values <- seq(from = 0.0, to = 10000.0, by=1)
  vect_of_norm_likeliks <- dnorm(values / 1000)
  return((vect_of_norm_likeliks))
}


return_t_likelik <- function(x) {
  x = as.vector(x)
  x = round(abs(x * 1000)) + 1
  x = replace(x, which(x >= length(vect_of_t_likeliks)), length(vect_of_t_likeliks) - 1)
  return(vect_of_t_likeliks[x])
}

getCytobands <- function(fileName, removeCentromeres) {
  cytobands <- read.table(fileName,stringsAsFactors = F, header = F, sep="\t", row.names=NULL)
  left_borders <- vector(mode="list", length=nrow(cytobands)/2)
  right_borders <- vector(mode="list", length=nrow(cytobands)/2)
  ends_of_chroms <- vector(mode="list", length=nrow(cytobands)/2)
  odd_numbers <- seq(from=1, to=nrow(cytobands), by=2)
  even_numbers <- seq(from=2, to=nrow(cytobands), by=2)
  names(left_borders) = as.vector(t(cytobands[,1]))[odd_numbers]
  names(right_borders) = as.vector(t(cytobands[,1]))[even_numbers]
  names(ends_of_chroms) = as.vector(t(cytobands[,1]))[even_numbers]
  for (i in 1:length(odd_numbers)) {
    if (removeCentromeres) {
      left_borders[[i]] = round((cytobands[odd_numbers[i], 2] + cytobands[even_numbers[i], 3]) / 2) - 1
      right_borders[[i]] = round((cytobands[odd_numbers[i], 2] + cytobands[even_numbers[i], 3]) / 2) + 1
    } else {
      left_borders[[i]] = cytobands[odd_numbers[i], 2]
      right_borders[[i]] = cytobands[even_numbers[i], 3]
    }
    ends_of_chroms[[i]] = cytobands[even_numbers[i], 5]
  }
  return(list(left_borders, right_borders, ends_of_chroms))
}


EstimateModeSimple <- function(x) {
  density_of_x <-  density(x, kernel="gaussian", bw="SJ")
  mu = density_of_x$x[which.max(density_of_x$y)]
  mu
}

lehmanHodges <- function(x) {
  allCombs <- combn(x, 2, FUN=mean)
  averages <- c(x, allCombs)
  return(median(averages))
}


gc_and_sample_size_normalise <- function(info, coverages, averageCoverage=T, allowedChroms=NULL) {
  # allowedChroms is the list, index in the list = column in coverages
  coverages[which(coverages < 10^-20)] <- (10^-20)
  
  if (!averageCoverage) {
    for (i in 1:nrow(coverages)) {
      coverages[i,] = coverages[i,] / (info[i,3] - info[i,2])
    }
  }
  
  autosomes <- which(!info[,1] %in% c("chrX", "chrY"))
  

  
  coverages = log2(coverages)
  
  gcs <- info[,4]
  uniques_gcs <- unique(gcs)
  uniquesGcsToExclude = c()
  if (opt$panelGC) {
    empricial_criterion_for_exclusion = 7
    if (nrow(coverages) > 50000) {
      empricial_criterion_for_exclusion = 12
    }
    if (nrow(coverages) > 100000) {
      empricial_criterion_for_exclusion = 40
    }
  } else {
    empricial_criterion_for_exclusion = 25
    if (nrow(coverages) > 10000) {
      empricial_criterion_for_exclusion = 50
    }
    if (nrow(coverages) > 100000) {
      empricial_criterion_for_exclusion = 100
    }
  }
  
  for (i in 1:length(uniques_gcs)) {
    if (length(which(gcs == uniques_gcs[i])) < empricial_criterion_for_exclusion) {
      uniquesGcsToExclude = c(uniquesGcsToExclude, i)
    }
  }
  if (!length(uniquesGcsToExclude) == 0)
  uniques_gcs = uniques_gcs[-uniquesGcsToExclude]
  print(paste("Percentage of regions remained after GC correction:", length(which(gcs %in% uniques_gcs)) / length(gcs)))
  
  if (is.null(allowedChroms)) {
    allowedChromosomesAutosomesOnly = autosomes
    gc_normalisation_factors = foreach (i = 1:length(uniques_gcs), .combine="rbind", .export=c("EstimateModeSimple", "lehmanHodges")) %dopar% {
      curr_gc = uniques_gcs[i]
      vector_of_gc <- which(gcs == curr_gc)
      vector_of_gcs_in_allowed_chroms = intersect(vector_of_gc, allowedChromosomesAutosomesOnly)
      if (length(vector_of_gcs_in_allowed_chroms) >= 50) {
        gc_norm_factor <- as.vector(apply(coverages[vector_of_gcs_in_allowed_chroms,], 2, median))
      } else {
        gc_norm_factor = as.vector(apply(coverages[vector_of_gcs_in_allowed_chroms,], 2, lehmanHodges))
      }
      gc_norm_factor
    }
  } else {
    # The allowed regions of a sample do not depend on the GC value: find them once per sample
    # (they used to be recomputed for every GC value)
    allowedRegionsOfSamples = lapply(1:ncol(coverages), function(j) {
      tumorName = colnames(coverages)[j]
      position <- which(substring(names(allowedChroms), 1, nchar(tumorName)) == tumorName)
      allowedChromosomesAutosomesOnly = c()
      if (length(position) == 1) {
        if (!is.null(allowedChroms[[position]]))
        for (allowedArm in allowedChroms[[position]]) {
          splittedValue <- strsplit(allowedArm, "-")
          chrom = splittedValue[[1]][1]
          if (!chrom %in% c("chrX", "chrY", "X", "Y")) {
            startOfArm = as.numeric(splittedValue[[1]][2])
            endOfArm = as.numeric(splittedValue[[1]][3])
            allowedChromosomesAutosomesOnly = union(allowedChromosomesAutosomesOnly, which(info[,1] == chrom &
                                                                                             info[,2] >= startOfArm &
                                                                                             info[,3] <= endOfArm))
          }
        }
      } 
      if (length(allowedChromosomesAutosomesOnly) < 0.1 * nrow(info))
        allowedChromosomesAutosomesOnly = which(!info[,1] %in% c("chrX", "chrY"))
      allowedChromosomesAutosomesOnly
    })
    gc_normalisation_factors = foreach (i = 1:length(uniques_gcs), .combine="rbind", .export=c("EstimateModeSimple", "lehmanHodges")) %dopar% {
      curr_gc = uniques_gcs[i]
      vector_of_gc <- which(gcs == curr_gc)
      gc_norm_factor = rep(1, ncol(coverages))
      for (j in 1:ncol(coverages)) {
        allowedChromosomesAutosomesOnly = allowedRegionsOfSamples[[j]]
        vector_of_gcs_in_allowed_chroms = intersect(vector_of_gc, allowedChromosomesAutosomesOnly)
        borderOfDistnace = 0.00
        while (length(vector_of_gcs_in_allowed_chroms) < 20) {
          borderOfDistnace = borderOfDistnace + 0.01
          tmpVectorOfGC = which(gcs %in% c(curr_gc + seq(from=-borderOfDistnace, to=borderOfDistnace, by=0.01)))
          vector_of_gcs_in_allowed_chroms = intersect(tmpVectorOfGC, allowedChromosomesAutosomesOnly)
        }
        if (length(vector_of_gcs_in_allowed_chroms) >= 50) {
          gc_norm_factor[j] = median(coverages[vector_of_gcs_in_allowed_chroms,j])
        } else {
          gc_norm_factor[j] = lehmanHodges(coverages[vector_of_gcs_in_allowed_chroms,j])
        }
      }
      gc_norm_factor
    }
  }

  
  for (i in 1:length(uniques_gcs)) {
    rowsWithThatGC <- which(gcs == uniques_gcs[i])
    # vectorised over all rows with this GC value (was a loop over single rows)
    coverages[rowsWithThatGC,] = sweep(coverages[rowsWithThatGC,,drop=F], 2, gc_normalisation_factors[i,], FUN="-")
  }
  
  infoToRemoveDueGC = matrix(0, nrow=0, ncol=ncol(info))
  colnames(infoToRemoveDueGC) = colnames(info)
  if (length(which(! gcs %in% uniques_gcs)) > 0) {
    infoToRemoveDueGC = info[which(! gcs %in% uniques_gcs),]
    coverages <- coverages[-which(! gcs %in% uniques_gcs),]
    info <- info[-which(! gcs %in% uniques_gcs),]
  }
  
  return(list(2 ** (coverages), info, infoToRemoveDueGC))
}









getBordersOfChromosomes <- function(bedFile) {
  prevChrom = "chrN"
  bordersOfChroms <- c()
  for (j in 1:nrow(bedFile)) {
    if (bedFile[j,1] != prevChrom) {
      bordersOfChroms <- c(bordersOfChroms, j)
      prevChrom = bedFile[j,1]
    }
  }
  return(bordersOfChroms)
}



















# median(matr[,j]) > threshold for every column j, without sorting every column:
# the median exceeds the threshold iff more than half of the values do. Only for an even number of
# rows with exactly half of the values above the threshold (or NAs) the median itself is needed.
columnMediansAboveThreshold <- function(matr, threshold) {
  numberOfRows = nrow(matr)
  numberAbove = colSums(matr > threshold)
  result = numberAbove > numberOfRows / 2
  undecided = which(is.na(numberAbove) | (numberOfRows %% 2 == 0 & numberAbove == numberOfRows / 2))
  for (column in undecided) {
    result[column] = median(matr[,column]) > threshold
  }
  return(result)
}

# For every SNV (rows of bafTable: chrom, start, end, ...) the index of the first row of bedFile on the
# same chromosome with start - margin <= SNV start and end + margin >= SNV end; 0 if there is none.
findClosestBedRegions <- function(bafTable, bedFile, margin) {
  result = rep(0, nrow(bafTable))
  bedChroms = as.character(bedFile[,1])
  bedStarts = as.numeric(bedFile[,2]) - margin
  bedEnds = as.numeric(bedFile[,3]) + margin
  snvChroms = as.character(bafTable[,1])
  snvStarts = as.numeric(bafTable[,2])
  snvEnds = as.numeric(bafTable[,3])
  for (chrom in unique(snvChroms)) {
    snvRows = which(snvChroms == chrom)
    bedRows = which(bedChroms == chrom)
    if (length(bedRows) == 0) next
    startsChr = bedStarts[bedRows]
    endsChr = bedEnds[bedRows]
    if (is.unsorted(startsChr) | anyNA(startsChr) | anyNA(endsChr) | anyNA(snvStarts[snvRows]) | anyNA(snvEnds[snvRows])) {
      # bed file not sorted: check the regions one SNV at a time
      for (i in snvRows) {
        found = which(startsChr <= snvStarts[i] & endsChr >= snvEnds[i])
        if (length(found) > 0) result[i] = bedRows[found[1]]
      }
      next
    }
    # Starts are sorted, so the regions starting early enough are the first lastCandidate ones.
    # The first region whose end reaches the SNV end is where the running maximum of ends first reaches it.
    lastCandidate = findInterval(snvStarts[snvRows], startsChr)
    firstReaching = findInterval(snvEnds[snvRows], cummax(endsChr), left.open=TRUE) + 1
    found = which(firstReaching <= lastCandidate)
    result[snvRows[found]] = bedRows[firstReaching[found]]
  }
  return(result)
}

find_final_state <- function(start, end, initial_state, matrix_of_likeliks_local, blocked_states, penalties) {
  super_small_likelik = -10^20
  # colSums gives exactly apply(, 2, sum), and M - v exactly sweep(M, 1, v)
  centralRows = min(start + 1, end):(max(end - 1, start))
  sweeped_matrix <- matrix_of_likeliks_local[centralRows,,drop=F] - matrix_of_likeliks_local[centralRows,initial_state]
  res_within_read_depth_only <- colSums(sweeped_matrix)
  res_within <- res_within_read_depth_only
  res_within_median_above <- columnMediansAboveThreshold(sweeped_matrix, 10**-4)
  if (length(penalties) == ncol(sweeped_matrix)) {
    res_within = res_within + penalties
  }
  res_within[blocked_states] = max(res_within) + 1
  res_within[which(res_within_median_above)] = max(res_within) + 1
  cn_state_by_central_points <- which.min(res_within)
  
  only_central=F
  sweeped_matrix <- matrix_of_likeliks_local[(start):(end),,drop=F] - matrix_of_likeliks_local[(start):(end),initial_state]
  res_read_depth_only <- colSums(sweeped_matrix)
  res <- res_read_depth_only
  res[which(columnMediansAboveThreshold(sweeped_matrix, 10**-4))] = max(res) + 1
  likelihood_score_including_all_tiles <- min(res[cn_state_by_central_points], res_within[cn_state_by_central_points])
  if (likelihood_score_including_all_tiles == res_within[cn_state_by_central_points]) {
    only_central=T
  }
  
  if (!only_central) {
    likelihood_score_all_tiles_read_depth_only <- res_read_depth_only[cn_state_by_central_points]
  } else {
    likelihood_score_all_tiles_read_depth_only <- res_within_read_depth_only[cn_state_by_central_points]
  }

  
  return(c(likelihood_score_including_all_tiles, cn_state_by_central_points, likelihood_score_all_tiles_read_depth_only))#, for_output))
}



intersectionOfTwoIntervals = function(start1, end1, start2, end2) {
  if (end1 < start2 | end2 < start1) {
    return(-1)
  } else {
    first = max(start1, start2)
    second = min(end1, end2)
    return(second - first)
  }
}

find_one_CNV <- function(j, k, main_state, threshold, matrix_of_likeliks_local, min_CNV_len, blocked_states) {
  # sweeping the likelihoods
  subset_matrix <- -1 * matrix_of_likeliks_local[j:k,,drop=F]
  matrix_of_BFs <- subset_matrix - subset_matrix[,main_state]
  coords_of_CNVs <- c(0,0,0,0)
  best_bf <- 0
  value <- threshold
  sequence_for_iteration = seq(1:ncol(matrix_of_BFs))
  sequence_for_iteration = setdiff(sequence_for_iteration, c(blocked_states, main_state))
  # One Kadane scan per copy-number state takes microseconds, so this runs sequentially:
  # sending matrix_of_BFs to cluster workers (as the former foreach %dopar% did on every
  # call) cost far more than the computation itself.
  if (Rcpp_global & is.double(matrix_of_BFs) & length(sequence_for_iteration) > 0) {
    # all states in one C++ call, same results as the line below
    detectedCNVs = maxSubArraySumColumns(matrix_of_BFs, as.integer(sequence_for_iteration))
  } else {
    detectedCNVs = t(vapply(sequence_for_iteration, function(i) {as.numeric(maxSubArraySum(matrix_of_BFs[,i]))}, numeric(3)))
  }
  detectedCNVs = matrix(detectedCNVs, ncol=3)
  resultCNV = detectedCNVs[which.max(detectedCNVs[,1]),]

  while (resultCNV[1] > threshold & resultCNV[3] - resultCNV[2] < min_CNV_len) {
    start = resultCNV[2]
    end = resultCNV[3]
    factor = resultCNV[1] / (threshold - 1)
    matrix_of_likeliks_local[(j + resultCNV[2] - 1):(j + resultCNV[3] - 1),] = as.matrix(matrix_of_likeliks_local[(j + resultCNV[2] - 1):(j + resultCNV[3] - 1),] / factor)
    if (end == start & min_CNV_len > 3)
      matrix_of_likeliks_local[start,] = 0
    subset_matrix <- -1 * matrix_of_likeliks_local[j:k,,drop=F]
    matrix_of_BFs <- subset_matrix - subset_matrix[,main_state]
    statesToRecalculate = c()
    for (i in 1:nrow(detectedCNVs)) {
      if (intersectionOfTwoIntervals(detectedCNVs[i,2], detectedCNVs[i,3], start, end) >= 0) {
        statesToRecalculate = c(statesToRecalculate, i)
        detectedCNVs[i,] = maxSubArraySum(matrix_of_BFs[,sequence_for_iteration[i]])
      }
    }
    resultCNV = detectedCNVs[which.max(detectedCNVs[,1]),]
  }
  if (resultCNV[1] > threshold) {
    resultCNV[2] = j + resultCNV[2] - 1
    resultCNV[3] = j + resultCNV[3] - 1
    resultCNV <- c(resultCNV, sequence_for_iteration[which.max(detectedCNVs[,1])])
  } else {
    resultCNV = coords_of_CNVs
  }
  coords_of_CNVs = unname(resultCNV)
  return(list(coords_of_CNVs, matrix_of_likeliks_local))
}


find_all_CNVs <- function(minimum_length_of_CNV, threshold, price_per_tile, initial_state, matrix_of_likeliks_local, very_initial_state, blocked_states=c(), penalties=c()) {
  vector_of_regions <- matrix(c(-10, 1, nrow(matrix_of_likeliks_local), initial_state), nrow=1, ncol=4)
  found_CNVs <- matrix(nrow=0, ncol=11)
  i = 1
  counter = 0
  while(i <= nrow(vector_of_regions)){
    current_region_to_look_for_CNVs = vector_of_regions[i,]
    start = current_region_to_look_for_CNVs[2]
    end = current_region_to_look_for_CNVs[3]
    allowed_length = max(3, minimum_length_of_CNV)
    flag_not_found_or_too_short = F
    if (end - start > allowed_length){
      listOfFoundCNVs = find_one_CNV(start, end, current_region_to_look_for_CNVs[4], threshold, matrix_of_likeliks_local, minimum_length_of_CNV, blocked_states)
      found_CNV = listOfFoundCNVs[[1]]
      matrix_of_likeliks_local = listOfFoundCNVs[[2]]
      if (found_CNV[4] == 0)
        flag_not_found_or_too_short = T
    } else {
      flag_not_found_or_too_short = T
    }
    if (flag_not_found_or_too_short) {
      # if we do not segment further we add CNV to the list - found CNV is not significant or 
      result_CNV <- current_region_to_look_for_CNVs
      if (current_region_to_look_for_CNVs[4] != initial_state & end - start >= minimum_length_of_CNV){
        bf_and_state <- find_final_state(start, end, very_initial_state, matrix_of_likeliks_local, blocked_states, penalties)
        result_CNV[1] = bf_and_state[1]
        result_CNV[4] = bf_and_state[2]
        likelik_score_read_depth_only <- bf_and_state[3]
        if (bf_and_state[2] != initial_state & bf_and_state[1] < min(-threshold,  -price_per_tile * (end - start + 1))) {#}  & median(matrix_of_likeliks_local[start:end,bf_and_state[2]] - matrix_of_likeliks_local[start:end,very_initial_state]) <= 0) {
          if (likelik_score_read_depth_only < -threshold) {
            found_CNVs <- rbind(found_CNVs, result_CNV)
          }
        }
      }
    } else if (found_CNV[4] != 0 & found_CNV[3] - found_CNV[2] < minimum_length_of_CNV) {
      # found CNV is too short!
      factor = found_CNV[1] / (threshold - 1)
      matrix_of_likeliks_local[found_CNV[2]:found_CNV[3],] = as.matrix(matrix_of_likeliks_local[found_CNV[2]:found_CNV[3],] / factor)

      matrix_for_calculations <- colSums(matrix_of_likeliks_local[start:end,,drop=F] - matrix_of_likeliks_local[start:end, initial_state])
      determined_state <- which.min(matrix_for_calculations)
      BF <- -1 * min(matrix_for_calculations)
      current_region_to_look_for_CNVs <- c(BF, start, end, determined_state)
      vector_of_regions <- rbind(vector_of_regions, current_region_to_look_for_CNVs)
    } else {
      # found CNV is significant and long
      start_of_CNV <- found_CNV[2]
      end_of_CNV <- found_CNV[3]
      new_state <- found_CNV[4]
      # segment found CNV itself
      if (end_of_CNV - start_of_CNV >= minimum_length_of_CNV) {
        vector_of_regions <- rbind(vector_of_regions, found_CNV)
      }
      if (start_of_CNV - start >= minimum_length_of_CNV) { # if left part is big enough to add! CAUTION!!!
        matrix_for_calculations <- colSums(matrix_of_likeliks_local[start:max(start, start_of_CNV - 1),,drop=F] - matrix_of_likeliks_local[start:max(start, start_of_CNV - 1), current_region_to_look_for_CNVs[4]])
        determined_state <- which.min(matrix_for_calculations)
        BF <- -1 * min(matrix_for_calculations)
        left_part <- c(BF, start, start_of_CNV - 1, determined_state)
        vector_of_regions <- rbind(vector_of_regions, left_part)
      }
      if (end - end_of_CNV >= minimum_length_of_CNV) { # if right part is big enough to add! CAUTION!!!
        matrix_for_calculations <- colSums(matrix_of_likeliks_local[min(end, end_of_CNV + 1):end,,drop=F] - matrix_of_likeliks_local[min(end, end_of_CNV + 1):end, current_region_to_look_for_CNVs[4]])
        determined_state <- which.min(matrix_for_calculations)
        BF <- -1 * min(matrix_for_calculations)
        right_part <- c(BF, end_of_CNV + 1, end, determined_state)
        vector_of_regions <- rbind(vector_of_regions, right_part)
      }
    }
    i = i + 1
  }
  return(found_CNVs)
}










outputSegmentsAndDotsFromListOfCNVs <- function(toyBedFile, foundCNVs, startOfChromPiece, endOfChromPiece, outputFileNameCNVs, 
                                         outputFileNameDots, ID, dotsCoords, reverseFunctionUsedToTransform, cn_states, sdsOfDots=c(), outputQCFailed = F) {
  maxCopyNumber = 8
  if (nrow(toyBedFile) == 0 || length(dotsCoords) == 0) {
    return(0)
  } else {
    ### MAKE ANNOTATION TO TRACK FILES
    makeTrackAnnotation <- function(fileName) {
      if (!file.exists(fileName)) {
        file.create(fileName)
        fileConn<-file(fileName)
        if (length(sdsOfDots) != nrow(toyBedFile) | fileName != outputFileNameDots) {
        writeLines(c("#type=GENE_EXPRESSION",
                     paste0("#track graphtype=points name=\"", ID, " CNV calls", "\" color=0,0,255 altColor=255,0,0 maxHeightPixels=80:80:80 viewLimits=0:2:6 yLineMark=2 yLineOnOff=on"),
                     paste("ID", "chr", "start", "end", "loglik", "value", sep="\t")), fileConn)
        } else {
          writeLines(c("#type=GENE_EXPRESSION",
                       paste0("#track graphtype=points name=\"", ID, " CNV coverage", "\" color=0,0,255 altColor=255,0,0 maxHeightPixels=80:80:80 viewLimits=0:2:6 yLineMark=2 yLineOnOff=on"),
                       paste("ID", "chr", "start", "end", "variance", "value", sep="\t")), fileConn)
        }
        
        close(fileConn)
      }
    }
    
    makeTrackAnnotation(outputFileNameCNVs)
    makeTrackAnnotation(outputFileNameDots)
    
    if (nrow(toyBedFile) != length(dotsCoords)) {
      print("WARNING: Number of rows in bed file is different from number of dots to output into IGV vis file!")
      return(0)
    }
    copyNumberValues <- round(reverseFunctionUsedToTransform(dotsCoords, toyBedFile[,1]), digits=2)
    likelihoods <- rep(0, length(dotsCoords))
    
    chromosome = toyBedFile[1,1]
    if (nrow(foundCNVs) > 0) {
      if (foundCNVs[1,1] != -1000) {
        for (i in 1:nrow(foundCNVs)) {
          elem = foundCNVs[i,]
          dotsWithinCNV <- elem[2]:elem[3]
          #copyNumberValues[dotsWithinCNV] = cn_states[elem[4]]
          likelihoods[dotsWithinCNV] = elem[1]
          valueToDisplay = min(maxCopyNumber, cn_states[elem[4]])
          copyNumberSegment = matrix(c(ID, chromosome, toyBedFile[elem[2], 2], toyBedFile[elem[3], 3], round(-1 * elem[1], digits=2), valueToDisplay), nrow=1, ncol=6)
          write(paste(copyNumberSegment[1,], collapse="\t"), file=outputFileNameCNVs, append=TRUE)
        }
      }
    }
    # All dots are written with one write() call (writing them line by line, re-opening the
    # file each time, was one of the slowest parts of the calling). Same output as before.
    valuesToDisplay = pmin(maxCopyNumber, copyNumberValues)
    if (length(sdsOfDots) == length(copyNumberValues)) {
      scoreColumn = round(as.numeric(sdsOfDots), digits = 4)
    } else {
      scoreColumn = round(as.numeric(likelihoods), digits = 2)
    }
    write(paste(ID, chromosome, toyBedFile[,2], toyBedFile[,3], scoreColumn, valuesToDisplay, sep="\t"),
          file=outputFileNameDots, append=TRUE)
    if (nrow(bedPositionsThatWillBeFiltered) > 0 & outputQCFailed) {
      write(paste(ID, bedPositionsThatWillBeFiltered[,1], bedPositionsThatWillBeFiltered[,2], bedPositionsThatWillBeFiltered[,3],
                  as.character(bedPositionsThatWillBeFiltered[,6]), -0.2, sep="\t"),
            file=outputFileNameDots, append=TRUE)
    }
  }
 
}






cleanDatasetFromLowCoveredFiles <- function(normal, bedFile) {
  # 90% quantile for sex chromosomes, median otherwise (same values as the former row-by-row
  # sapply; names=FALSE skips building names, which took most of the time)
  onSexChromosomes = bedFile[,1] %in% c("chrX", "chrY")
  medians = rep(0, nrow(normal))
  if (any(onSexChromosomes))
    medians[onSexChromosomes] = rowQuantiles(normal[onSexChromosomes,,drop=F], 0.9)
  if (any(!onSexChromosomes))
    medians[!onSexChromosomes] = rowQuantiles(normal[!onSexChromosomes,,drop=F], 0.5)
  minAllowedCoverage = 0
  rowsToRemove <- which(medians <= minAllowedCoverage)
  return(rowsToRemove)
}






lengthBasedNormalization = function(coverage, bedFile, allowedChroms="") {
  lengthBed = round(log2(bedFile[,3] - bedFile[,2]), digits=1)
  topPercent = quantile(lengthBed, 0.95)
  lengthBed[which(lengthBed > topPercent)] = topPercent
  bottomPercent = quantile(lengthBed, 0.05)
  lengthBed[which(lengthBed < bottomPercent)] = bottomPercent
  orderOfLengths = order(lengthBed)
  chroms <- bedFile[orderOfLengths, 1]
  lengthBedOrdered = lengthBed[orderOfLengths]
  chromsToRemainSex = which(!chroms %in% c("chrX", "chrY"))
  
  
  for (j in 1:ncol(coverage)) {
    chromsToRemain = c()
    # identical() instead of ==: allowedChroms is a list when BAFs are used, and since
    # R 4.2 an if() condition of length > 1 is an error
    if (identical(allowedChroms, "")) {
      chromsToRemain = chromsToRemainSex
    } else {
      tumorName = colnames(coverage)[j]
      position <- which(startsWith(names(allowedChroms), prefix=tumorName))
      chromsToRemain = c()
      if (length(position) == 1 ) {
        if (!is.null(allowedChroms[[position]]))
        for (allowedArm in allowedChroms[[position]]) {
          splittedValue <- strsplit(allowedArm, "-")
          chrom = splittedValue[[1]][1]
          if (!chrom %in% c("chrX", "chrY", "X", "Y")) {
            startOfArm = as.numeric(splittedValue[[1]][2])
            endOfArm = as.numeric(splittedValue[[1]][3])
            chromsToRemain = union(chromsToRemain, which(bedFile[,1] == chrom &
                                                           bedFile[,2] >= startOfArm &
                                                           bedFile[,3] <= endOfArm))
          }
        }
      } 
      if (length(chromsToRemain) == 0 | length(chromsToRemain) < 0.1 * nrow(bedFile))
        chromsToRemain = chromsToRemainSex
    }
    lengthBedOrderedLocal = lengthBedOrdered[chromsToRemain]
    
    
    
    
    coverageForNormalization = coverage[orderOfLengths,j]
    medians <- rep(1, length(lengthBed))
    if (length(chromsToRemain) > 0.1 * nrow(bedFile)) {
      listOfMedians = list()
      coverageForNormalizationWithoutBadRegions = coverageForNormalization[chromsToRemain]
      zerosInData = which(coverageForNormalizationWithoutBadRegions < 0.001)
      coverageForNormalizationWithoutZeros = coverageForNormalizationWithoutBadRegions
      if (length(zerosInData > 0)) {
        coverageForNormalizationWithoutZeros = coverageForNormalizationWithoutBadRegions[-zerosInData]
        lengthBedOrderedLocal = lengthBedOrderedLocal[-zerosInData]
      }
      lws = lowess(sqrt(coverageForNormalizationWithoutZeros) ~ lengthBedOrderedLocal, f=2/3)
      
      for (i in 1:length(coverageForNormalization)) {
        lengthOfRegions = lengthBed[i]
        if (as.character(lengthOfRegions) %in% names(listOfMedians)) {
          medians[i] = listOfMedians[[as.character(lengthOfRegions)]]
        } else {
          
          closestX = which.min(abs(lws$x - lengthOfRegions))
          listOfMedians[[as.character(lengthOfRegions)]]  = lws$y[closestX]
          medians[i] = listOfMedians[[as.character(lengthOfRegions)]]
        }
      }
      medians[which(medians == 0)] = median(coverageForNormalizationWithoutBadRegions)
    }
    coverage[,j] = coverage[,j] / (medians ** 2)
  }
  return(coverage)
}



cutX <- function(vec) {
  newVec <- vec
  for (i in 1:length(vec)) {
    elem = vec[i]
    if (startsWith(elem, "X")) {
      newVec[i] = substr(elem, 2, nchar(elem))
    }
  }
  return(newVec)
}



robust_correlation <- function(robust_std, estimation_of_center_x, estimation_of_center_y, x, y) {
  square_root_of_two <- sqrt(2) 
  std_of_x <- robust_std(x)
  std_of_y <- robust_std(y)
  if (std_of_x == 0 | std_of_y == 0) {return(0)}
  first_component = (x - estimation_of_center_x) / (square_root_of_two * std_of_x)
  second_component = (y - estimation_of_center_y) / (square_root_of_two * std_of_y)
  u = first_component + second_component
  v = first_component - second_component
  var_of_u = robust_std(u) ** 2
  var_of_v = robust_std(v) ** 2
  r = (var_of_u - var_of_v) / (var_of_u + var_of_v + 10**-10)
  return(r)
}

robust_correlation_short <- function(robust_std_x, robust_std_y, x, y, robust_std) {
  # use only if data is centered around 0!
  square_root_of_two <- sqrt(2) 
  std_of_x <- robust_std_x
  std_of_y <- robust_std_y
  if (std_of_x == 0 | std_of_y == 0) {return(0)}
  first_component = (x) / (square_root_of_two * std_of_x)
  second_component = (y) / (square_root_of_two * std_of_y)
  u = first_component + second_component
  v = first_component - second_component
  var_of_u = robust_std(u) ** 2
  var_of_v = robust_std(v) ** 2
  r = (var_of_u - var_of_v) / (var_of_u + var_of_v + 10**-10)
  return(r)
}

correlationMatrixForPairedLikelik <- function(x, y, robust_std_x=NULL, robust_std_y=NULL) {
  if (is.null(robust_std_x) & is.null(robust_std_y)) {
    correlationBetweenValues <- robust_correlation(Qn, 0, 0, x, y)
  } else {
    correlationBetweenValues=robust_correlation_short(robust_std_x, robust_std_y, x, y, Qn)
  }
  return(matrix(c(1,correlationBetweenValues,correlationBetweenValues,1), nrow=2))
}


findRegionsToFilerOutDueSystematicallyLowCoverage <- function(normal, tumor=NULL) {
  quantilesOfRowsNorm <- rowQuantiles(normal, 0.9)
  if (!is.null(tumor)) {
    quantilesOfRowsTum <- rowQuantiles(tumor, 0.9)
    minimums <- apply(rbind(quantilesOfRowsNorm, quantilesOfRowsTum), 2, min)
    return(which(minimums < 0.3))
  } else {
    return(which(quantilesOfRowsNorm < 0.3))
  }
}


trimValues <- function(values, perc) {
  if (perc > 0.5) perc = 1 - perc
  values[which(values > quantile(values, 1 - perc))] = quantile(values, 1 - perc)
  values[which(values < quantile(values, perc))] = quantile(values, perc)
  return(values)
}


checkForDuplicatesAndRemove <- function(matr, sampleNameToRemain=NULL) {
  summaries <- apply(matr, 2, summary)
  indicesToRemove = c()
  for (i in 1:ncol(summaries)) {
    for (j in 1:ncol(summaries)) {
      if (i != j & identical(summaries[,i], summaries[,j])) {
        if (!is.null(sampleNameToRemain)) {
          if (colnames(matr)[i] == sampleNameToRemain & !colnames(matr)[j] == sampleNameToRemain) {
            indicesToRemove = c(indicesToRemove, j)
          }
          if (colnames(matr)[j] == sampleNameToRemain & !colnames(matr)[i] == sampleNameToRemain) {
            indicesToRemove = c(indicesToRemove, i)
          }
          if  (!colnames(matr)[j] == sampleNameToRemain & !colnames(matr)[i] == sampleNameToRemain) {
            if (j > i) {
              indicesToRemove = c(indicesToRemove, j)
            }
          }
        } else {
          if (j > i) {
            indicesToRemove = c(indicesToRemove, j)
          }
        }
      }
    }
  }
  if (length(indicesToRemove) > 0) {
    print("Attention - duplicates in your dataset!")
    print(paste("We removed duplicates with names", paste(colnames(matr)[unique(indicesToRemove)], collapse = ", ")))
    return(matr[,-indicesToRemove])
  }
 return(matr)
}



determineAverageDepth <- function(rawCoverage, bedFile) {
  avgDepth <- apply(as.matrix(rawCoverage[which(!bedFile[,1] %in% c("chrX","chrY")),]), 2, median)
  avgDepth
}


writeOutLevelOfNoiseVersusCoverage <- function(avgDepth, gcNormalisedCov, bedFile, nameForOutputFile) {
  namesOfOutputFile = colnames(gcNormalisedCov)
  noises <- round(apply(gcNormalisedCov[which(!bedFile[,1] %in% c("chrX","chrY")),], 2, mad), digits = 2)
  tableForOutput <- cbind(namesOfOutputFile, noises, avgDepth)
  write.table(file = nameForOutputFile, tableForOutput, row.names = F, quote = F, sep="\t")
}


addParalogousRegions <- function(left_borders, right_borders, ends_of_chroms) {
  paralogousX = opt$par
  paralogousX = strsplit(paralogousX, ";")
  coords = c()
  for (parRegion in paralogousX[[1]]) {
    splitted = strsplit(parRegion, ":")[[1]]
    chrom = splitted[1]
    splittedCoords = strsplit(splitted[2], "-")[[1]]
    coords = c(coords, as.numeric(splittedCoords[1]), as.numeric(splittedCoords[2]))
  }
  coords=sort(coords)
  startX = coords[2]
  ends_of_chroms[[chrom]] = coords[3]
  left_borders[[paste0(chrom, "P")]] = coords[2]
  right_borders[[paste0(chrom, "P")]] = coords[3]
  ends_of_chroms[[paste0(chrom, "P")]] = coords[4]
  
  answer = list()
  answer[[1]] = startX
  answer[[2]] = left_borders
  answer[[3]] = right_borders
  answer[[4]] = ends_of_chroms
  
  return(answer)
}


# Use the C++ version of maxSubArraySum when Rcpp is available AND a compiler works;
# otherwise (e.g. no build tools installed) fall back to the pure R version below.
if (Rcpp_global) {
  Rcpp_global = tryCatch({
  # one compilation for all C++ helpers (each cppFunction call compiles separately)
  sourceCpp(code='#include <Rcpp.h>
#include <algorithm>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector maxSubArraySum(NumericVector x) {
              double bestSoFar = 0;
              double bestNow = 0;
              int bestStartIndexSoFar = -1;
              int bestStopIndexSoFar = -1;
              int bestStartIndexNow = -1;
              double value;
              
              
              int vec_size = x.size();
              for (int i = 0; i < vec_size; ++i) {
              value = bestNow + x[i];
              if (value > 0) {
              if (fabs(bestNow) < std::numeric_limits<double>::epsilon()) {
              bestStartIndexNow = i;
              }
              bestNow = value;
              } else {
              bestNow = 0;
              }
              if (bestNow > bestSoFar) {
              bestSoFar = bestNow;
              bestStopIndexSoFar = i;
              bestStartIndexSoFar = bestStartIndexNow;
              }
              }
              
              NumericVector out(3);
              out[0] = bestSoFar;
              if (bestStartIndexSoFar > -0.5) {
              out[1] = bestStartIndexSoFar + 1;
              }
              if (bestStopIndexSoFar > -0.5) {
              out[2] = bestStopIndexSoFar + 1;
              }
              return out;
}

// Likelihood matrix from a tabulated density, as form_matrix_of_likeliks_one_sample computes it in R
// (somatic/helpersSomatic.R with indexOffset = 1, germline/helpersGermline.R with indexOffset = 0):
// index = round(abs((values[i] - states[l]) / sd * 1000)) + indexOffset, at least 1, at most length(table) - 1
// (return_likelik), out(i, l) = -2 * log(table[index] / sd + addedConstant); NA where the index is NaN.
// sd is sdsLowStates[i] for states below lowStateLimit, sds[i] otherwise. Same operations as the R code.
// [[Rcpp::export]]
NumericMatrix likelihoodMatrixFromTable(NumericVector values, NumericVector sds, NumericVector sdsLowStates, double lowStateLimit,
                                        NumericVector states, NumericVector table, double addedConstant, double indexOffset) {
  R_xlen_t n = values.size();
  R_xlen_t numberOfStates = states.size();
  double lastIndex = table.size() - 1;
  NumericMatrix out(n, numberOfStates);
  for (R_xlen_t l = 0; l < numberOfStates; ++l) {
    NumericVector sdsOfState = (states[l] < lowStateLimit) ? sdsLowStates : sds;
    for (R_xlen_t i = 0; i < n; ++i) {
      double index = std::nearbyint(std::fabs((values[i] - states[l]) / sdsOfState[i] * 1000)) + indexOffset;
      if (ISNAN(index)) {
        out(i, l) = NA_REAL;
        continue;
      }
      if (index < 1) index = 1;
      if (index > lastIndex) index = lastIndex;
      out(i, l) = -2 * std::log(table[(R_xlen_t) index - 1] / sdsOfState[i] + addedConstant);
    }
  }
  return out;
}

// maxSubArraySum (above) for the given columns (1-based) of a matrix: row r is maxSubArraySum(x[, columns[r]])
// [[Rcpp::export]]
NumericMatrix maxSubArraySumColumns(NumericMatrix x, IntegerVector columns) {
  NumericMatrix out(columns.size(), 3);
  for (R_xlen_t r = 0; r < columns.size(); ++r) {
    NumericVector result = maxSubArraySum(x(_, columns[r] - 1));
    out(r, 0) = result[0];
    out(r, 1) = result[1];
    out(r, 2) = result[2];
  }
  return out;
}

// order statistic k (0-based) of v, as sort(x, partial = k + 1)[k + 1] in R
static double orderStatistic(std::vector<double>& v, size_t k) {
  std::nth_element(v.begin(), v.begin() + k, v.end());
  return v[k];
}

// median() of R for a vector without NAs (mean of the two middle values with the
// long double two-pass algorithm of R mean())
static double medianAsR(std::vector<double>& v) {
  size_t n = v.size();
  size_t half = (n + 1) / 2;
  if (n % 2 == 1) return orderStatistic(v, half - 1);
  double a = orderStatistic(v, half - 1);
  double b = *std::min_element(v.begin() + half, v.end());
  long double s = (long double) a + (long double) b;
  s /= 2;
  if (R_FINITE((double) s)) {
    long double t = ((long double) a - s) + ((long double) b - s);
    s += t / 2;
  }
  return (double) s;
}

// quantile(x, probs = p, names = FALSE) (type 7) of every row; rows must not contain NAs
// [[Rcpp::export]]
NumericVector rowQuantilesType7Cpp(NumericMatrix m, double p) {
  R_xlen_t nr = m.nrow(), nc = m.ncol();
  NumericVector out(nr);
  std::vector<double> v(nc);
  double index = 1 + std::max((double) nc - 1, 0.0) * p;
  double lo = std::floor(index), hi = std::ceil(index);
  for (R_xlen_t r = 0; r < nr; ++r) {
    for (R_xlen_t c = 0; c < nc; ++c) v[c] = m(r, c);
    double xlo = orderStatistic(v, (size_t) lo - 1);
    double qs = xlo;
    if (hi > lo) {
      double xhi = *std::min_element(v.begin() + (size_t) lo, v.end());
      if (index > lo && xhi != qs) {
        double h = index - lo;
        qs = (1 - h) * qs + h * xhi;
      }
    }
    out[r] = qs;
  }
  return out;
}

// medianWithoutHomozygous() of every row: median of the values > 0.3, 0 if there are none
// [[Rcpp::export]]
NumericVector rowMediansWithoutHomozygousCpp(NumericMatrix m) {
  R_xlen_t nr = m.nrow(), nc = m.ncol();
  NumericVector out(nr);
  std::vector<double> v;
  v.reserve(nc);
  for (R_xlen_t r = 0; r < nr; ++r) {
    v.clear();
    for (R_xlen_t c = 0; c < nc; ++c) if (m(r, c) > 0.3) v.push_back(m(r, c));
    out[r] = v.empty() ? 0.0 : medianAsR(v);
  }
  return out;
}

// robustbase::Qn() of every row without the constant and the finite-sample correction:
// calls the robustbase own C routine Qn0 (passed as qn0Symbol, the address from
// getNativeSymbolInfo("Qn0", "robustbase")) once per row, exactly as Qn() does with .C().
// Rows must not contain NAs and must have at least 2 values.
// [[Rcpp::export]]
NumericVector rowQnRawCpp(NumericMatrix m, SEXP qn0Symbol, double k) {
  typedef void (*Qn0Function)(double*, int*, double*, int*, double*);
  Qn0Function qn0 = (Qn0Function) R_ExternalPtrAddrFn(qn0Symbol);
  R_xlen_t nr = m.nrow();
  int nc = m.ncol();
  int lengthOfK = 1;
  NumericVector out(nr);
  std::vector<double> x(nc);
  for (R_xlen_t r = 0; r < nr; ++r) {
    for (int c = 0; c < nc; ++c) x[c] = m(r, c);
    const void *vmax = vmaxget();
    double result = 0;
    qn0(x.data(), &nc, &k, &lengthOfK, &result);
    vmaxset(vmax);
    out[r] = result;
  }
  return out;
}', env = environment())
    TRUE
  }, error = function(e) {
    print(paste("Rcpp is installed but compiling the C++ helpers failed, using the slower R version:", conditionMessage(e)))
    FALSE
  })
}
if (!Rcpp_global) {
  maxSubArraySum <- function(x){
    coord_of_max = which.max(x)
    maximum_single_likelihood = x[coord_of_max]
    if (maximum_single_likelihood < 0) {
      return(c(maximum_single_likelihood, coord_of_max, coord_of_max))
    }
    bestSoFar = 0
    bestNow = 0
    bestStartIndexSoFar = -1
    bestStopIndexSoFar = -1
    bestStartIndexNow = -1
    for (i in 1:length(x)) {
      value = bestNow + x[i]
      if (value > 0) {
        if (bestNow == 0) {
          bestStartIndexNow = i
        }
        bestNow = value
      }
      else
        bestNow = 0
      
      if (bestNow > bestSoFar) {
        bestSoFar = bestNow
        bestStopIndexSoFar = i
        bestStartIndexSoFar = bestStartIndexNow
      }
    }
    return(c(bestSoFar, bestStartIndexSoFar, bestStopIndexSoFar))
  }
}




remove_batch_effects <- function(mat, k = 2, pseudo_count = 0.01, preserve_exact_zeroes = TRUE, row_baselines = 0) {
  row_baselines = row_baselines + pseudo_count
  # 1. Input Validation
  if (!requireNamespace("rsvd", quietly = TRUE)) {
    stop("The 'rsvd' package is required. Please install it.")
  }
  if (!is.matrix(mat) || !is.numeric(mat)) {
    stop("Input 'mat' must be a numeric matrix.")
  }
  
  # 2. Track Original Zeroes
  # We create a logical matrix of exact zeroes to mask them back later.
  zero_mask <- (mat == 0)
  
  # 3. Log-Transformation
  # Add the pseudo-count to safely handle zeroes, then log2.
  log_mat <- log2(mat + pseudo_count)
  
  # 4. Row Centering
  # Calculate the baseline for each region across all samples.
  #centered_mat <- log_mat - log2(row_baselines)
  if (length(row_baselines) == 1) {
	centered_mat = log_mat - log2(row_baselines)
  } else {
	  centered_mat <- sweep(log_mat, 2, log2(row_baselines), FUN = "-")
  }
  
  # 5. Robust Randomized PCA (The Denoising Engine)
  # The sparse biological variations (CNVs, aneuploidies) remain in S.
  print("Lambda will be set as default_lambda * k. Use lower (closer to 0, non negative) k if you want less denoising.")
  default_lambda <- 1 / sqrt(max(nrow(centered_mat), ncol(centered_mat)))
  rpca_res <- rsvd::rrpca(centered_mat, lambda = default_lambda * k, trace = FALSE)

  # 6. Reconstruction
  # We completely discard the batch effects (L) and reconstruct using 
  # only the sparse biological signals (S), adding the baseline back.
  #denoised_log <- rpca_res$S + log2(row_baselines)
    if (length(row_baselines) == 1) {
	  denoised_log <- rpca_res$S + log2(row_baselines)
	} else {
	  denoised_log = sweep(rpca_res$S, 2, log2(row_baselines), FUN = "+")
	}

  # 7. Reverse the Log-Transformation
  # Exponentiate and subtract the pseudo-count to return to linear space.
  denoised_mat <- (2^denoised_log) - pseudo_count
  
  # 8. Zero Handling & Clamping
  # RPCA variance shifting can occasionally push a low value slightly negative.
  # Since negative coverage is physically impossible, we clamp them to 0.
  denoised_mat[denoised_mat < 0] <- 0
  
  # Apply the zero-mask based on user preference
  if (preserve_exact_zeroes) {
    denoised_mat[zero_mask] <- 0
  }
  
  message("Denoising complete.")
  return(denoised_mat)
}

denoise_input_matrix <- function(bed, coverage, gender, num_of_components) {
	# Check if rsvd is installed; if not, install it from CRAN
	if (!requireNamespace("rsvd", quietly = TRUE)) {
	  message("Package 'rsvd' not found. Installing now...")
	  install.packages("rsvd", repos = "https://cloud.r-project.org")
	}

	# Load the library
	library(rsvd)
	# ---------------------------------------------------------
	# 1. Setup and Identification
	# ---------------------------------------------------------
	# Identify column indices for males and females
	male_cols <- which(gender == "M")
	female_cols <- which(gender == "F")

	# Extract the chromosome column (already containing chrXP/chrYP)
	chr_col <- bed[,1]

	# ---------------------------------------------------------
	# 2. Define Genomic Partitions (Masks)
	# ---------------------------------------------------------
	# Because PARs are re-labelled, we just look for exact X and Y matches
	mask_non_par_X <- chr_col == "chrX"
	mask_non_par_Y <- chr_col == "chrY"

	# Everything else (chr1-22, chrXP, chrYP) is treated as an autosome
	mask_autosomes_and_par <- !mask_non_par_X & !mask_non_par_Y

	# Initialize the final output matrix with the exact same dimensions
	final_denoised_matrix <- matrix(NA, 
									nrow = nrow(coverage), 
									ncol = ncol(coverage))
	final_denoised_matrix = coverage
	colnames(final_denoised_matrix) <- colnames(coverage)

	# ---------------------------------------------------------
	# 2. Process Group A: The "Super-Matrix" (Autosomes, PAR, & chrX)
	# ---------------------------------------------------------
	# Create a mask that grabs the entire genome EXCEPT non-PAR chrY
	mask_main_genome <- mask_autosomes_and_par | mask_non_par_X

	mat_main <- coverage[mask_main_genome, , drop = FALSE]
	
	row_mean = median(coverage[mask_autosomes_and_par,])

	if (nrow(mat_main) > 100) {
	  message("Processing Full Genome (Autosomes + PAR + Ploidy-Corrected X)...")
	  
	  # Step A: Identify which rows *inside our subset* are chrX
	  local_mask_X <- chr_col[mask_main_genome] == "chrX"
	  
	  # Step B: Ploidy-Correct the males ONLY on those specific chrX rows
	  mat_main[local_mask_X, male_cols] <- mat_main[local_mask_X, male_cols] * 2
	  
	  # Step C: Run the heavy denoising algorithm ONCE on the massive combined matrix
	   res_main <- remove_batch_effects(mat_main, k = num_of_components, pseudo_count = 0.01, row_baselines = row_mean)
	  #res_main <- remove_top_k_noise(mat_main, k = num_of_components, pseudo_count = 0.001, row_baselines = row_mean)


	  # Step D: Reverse the ploidy-correction to restore biological male baseline
	  res_main[local_mask_X, male_cols] <- res_main[local_mask_X, male_cols] / 2
	  
	  # Step E: Slot the cleanly processed super-matrix back into the final output
	  final_denoised_matrix[mask_main_genome, ] <- res_main
	}

	# ---------------------------------------------------------
	# 3. Process Group B: Non-PAR chrY (Males Only)
	# ---------------------------------------------------------
	mat_Y <- coverage[mask_non_par_Y, , drop = FALSE]
	row_mean = median(mat_Y[,male_cols,drop=F])

	if (nrow(mat_Y) > 20) {
	  message("Processing Non-PAR chrY (Males Only)...")
	  
	  res_Y <- mat_Y # Preserve female data exactly as is
	  
	 mat_Y_males <- mat_Y[, male_cols, drop = FALSE]
	 	 print(row_mean)
	 row_mean = apply(mat_Y_males, 2, median)
	 print(row_mean)
	res_Y_males <- remove_batch_effects(mat_Y_males, k = num_of_components, pseudo_count = 0.01, row_baselines = row_mean)
	res_Y[, male_cols] <- res_Y_males
	  #res_Y_males <- remove_top_k_noise(mat_Y_males, k = num_of_components, pseudo_count = 0.001, row_baselines = row_mean)

	  
	  final_denoised_matrix[mask_non_par_Y, ] <- res_Y
	}


	message("Full genomic matrix reconstruction complete.")
	return(final_denoised_matrix)
}




remove_top_k_noise <- function(mat, k = 2, pseudo_count = 0.01, row_baselines) {
  
  # 1. Log transform and center using Medians
  log_mat <- log2(mat + pseudo_count)
  centered_mat <- log_mat - log2(row_baselines)
  
  # 2. Outlier Masking (Protect the Aneuploidies/CNVs)
  # Calculate Median Absolute Deviation (MAD) for each row
  row_mads <- apply(centered_mat, 1, mad)
  
  # Create a temporary matrix where extreme biological outliers are flattened to 0
  # (0 is the baseline in our centered matrix). 
  # A threshold of 3 or 4 MADs easily catches deletions and duplications.
  masked_mat <- centered_mat
  outlier_threshold <- 3 * row_mads
  
  for (i in 1:nrow(masked_mat)) {
    outliers <- abs(masked_mat[i, ]) > outlier_threshold[i]
    masked_mat[i, outliers] <- 0 
  }
  
  # 3. Standard Randomized SVD (Now we can use 'k')
  # We calculate the batch effects purely on the masked, 'clean' background
  message(sprintf("Calculating top %d batch effects...", k))
  svd_res <- rsvd::rsvd(masked_mat, k = k)
  
  # 4. Project and Subtract
  # Reconstruct the noise using the components we found, and subtract it 
  # from the ORIGINAL, unmasked centered data to preserve the aneuploidies.
  noise_matrix <- svd_res$u %*% diag(svd_res$d, nrow=k, ncol=k) %*% t(svd_res$v)
  denoised_centered <- centered_mat - noise_matrix
  
  # 5. Reverse transformations
  denoised_log <- denoised_centered + log2(row_baselines)
  denoised_mat <- (2^denoised_log) - pseudo_count
  denoised_mat[denoised_mat < 0] <- 0
  
  return(denoised_mat)
}


# Denoising for tumor samples (--denoise in tumor-normal and tumor-only mode).
# The robust PCA above treats every large deviation shared by several samples as low rank, so in
# tumors it shrinks or removes arm-level and recurrent CNAs. Here the noise components are learned
# only from the high-pass part of the coverage: per sample, log2 coverage minus its running median
# along the genome (window 31 targets). CNAs are piecewise constant along the genome and stay in the
# running median; systematic noise (capture efficiency, GC, batches) is target-specific and stays in
# the residual. Targets in short runs that the running median keeps (focal CNAs, homozygous
# deletions) and single extreme values are masked, filled in by an EM low-rank fit and not used to
# fit the sample weights. The number of components is the number of singular values above the edge
# expected for pure noise (Marchenko-Pastur, x1.2), at most a third of the samples. Each sample's
# weights are a Huber regression of its residual on the components, and the fitted noise is divided
# out of the coverage (exact zeroes stay zero). Rows: targets, columns: samples, values on the
# linear scale (e.g. coverage relative to the cohort median).
denoise_somatic_matrix <- function(bed, coverage, window = 31, maxComponents = NULL, cutoff = 4, emIterations = 5) {
  if (nrow(coverage) < 200 || ncol(coverage) < 6) {
    print("Denoising skipped: it needs at least 6 samples and 200 regions.")
    return(list(coverage = coverage, components = 0))
  }
  logCov = log2(pmax(coverage, 1e-3))
  # blocks of consecutive targets: one chromosome, split at gaps > 3 Mb (centromeres)
  starts = as.numeric(bed[,2])
  newBlock = c(TRUE, bed[-1,1] != bed[-nrow(bed),1] | diff(starts) > 3e6)
  block = cumsum(newBlock)
  runningMedian = function(mat, w) {
    out = mat
    for (b in unique(block)) {
      i = which(block == b)
      ww = min(w, length(i) - (1 - length(i) %% 2))
      if (ww < 3) next
      for (j in 1:ncol(mat)) out[i,j] = runmed(mat[i,j], ww, endrule = "median")
    }
    out
  }
  residual = logCov - runningMedian(logCov, window)
  scales = apply(residual, 2, mad)
  scales[scales <= 0] = median(scales[scales > 0])
  z = sweep(residual, 2, scales, "/")
  shortRuns = runningMedian(residual, 5)
  shortRunScales = apply(shortRuns, 2, mad)
  shortRunScales[shortRunScales <= 0] = median(shortRunScales[shortRunScales > 0])
  mask = abs(z) > cutoff | sweep(abs(shortRuns), 2, 3 * shortRunScales, ">")
  z[mask] = 0
  nMax = min(ncol(z) %/% 3, 20)
  if (!is.null(maxComponents)) nMax = min(nMax, maxComponents)
  sv = svd(z, nu = nMax, nv = nMax)
  edge = sqrt(nrow(z)) + sqrt(ncol(z))
  k = sum(sv$d[seq_len(nMax)] > 1.2 * edge)
  print(paste0("Denoising: singular values / random noise edge: ", paste(round(head(sv$d, nMax + 1) / edge, 2), collapse=" "),
               "; ", k, " noise component(s) removed, ", round(100 * mean(mask), 2), "% of values masked."))
  if (k == 0) return(list(coverage = coverage, components = 0))
  for (it in seq_len(emIterations)) {
    fitted = sv$u[,1:k,drop=F] %*% (sv$d[1:k] * t(sv$v[,1:k,drop=F]))
    z[mask] = fitted[mask]
    sv = svd(z, nu = k, nv = k)
  }
  U = sv$u[,1:k,drop=F]
  for (j in 1:ncol(coverage)) {
    ok = !mask[,j]
    fit = MASS::rlm(residual[ok,j] ~ U[ok,,drop=F] - 1, psi = MASS::psi.huber, maxit = 50)
    coverage[,j] = coverage[,j] / 2 ^ as.numeric(U %*% coef(fit))
  }
  return(list(coverage = coverage, components = k))
}


# Row-wise statistics. With the C++ helpers they give exactly the same values as
# apply(m, 1, quantile, probs = p, names = FALSE), apply(m, 1, medianWithoutHomozygous) and
# apply(m, 1, robustbase::Qn), only much faster; otherwise (no Rcpp, NAs, too few columns)
# they fall back to parallelApply. A self-check at start-up switches the C++ path off if it
# ever disagrees with the R functions (e.g. another robustbase version).
rowStatsCpp_global = FALSE
qn0Symbol_global = NULL

rowQuantiles <- function(m, p) {
  if (rowStatsCpp_global && ncol(m) > 0 && nrow(m) > 0 && !anyNA(m)) return(rowQuantilesType7Cpp(m, p))
  parallelApply(m, 1, quantile, probs=p, names=FALSE)
}

rowMediansWithoutHomozygous <- function(m) {
  if (rowStatsCpp_global && ncol(m) > 0 && nrow(m) > 0) return(rowMediansWithoutHomozygousCpp(m))
  parallelApply(m, 1, medianWithoutHomozygous)
}

# robustbase::Qn with default constant and finite-sample correction, for every row
rowQn <- function(m) {
  n = ncol(m)
  if (rowStatsCpp_global && n >= 2 && nrow(m) > 0 && !anyNA(m)) {
    k = choose(n %/% 2 + 1, 2)
    raw = NULL
    # Qn itself dominates here, so with a cluster the rows are split over forked processes
    workers = get0("cl", envir = globalenv(), ifnotfound = NULL)
    if (!is.null(workers) && nrow(m) >= 10000) {
      chunks = split(seq_len(nrow(m)), cut(seq_len(nrow(m)), length(workers), labels = FALSE))
      results = tryCatch(parallel::mclapply(chunks, function(rows) rowQnRawCpp(m[rows,,drop=F], qn0Symbol_global, k), mc.cores = length(workers)),
                         error = function(e) NULL)
      if (!is.null(results) && all(vapply(results, is.numeric, logical(1))) && sum(lengths(results)) == nrow(m)) {
        raw = unlist(results, use.names = FALSE)
      }
    }
    if (is.null(raw)) raw = rowQnRawCpp(m, qn0Symbol_global, k)
    r = 2.21914 * raw
    if (n <= 12) {
      return(r * c(0.399356, 0.99365, 0.51321, 0.84401, 0.6122, 0.85877, 0.66993, 0.87344, 0.72014, 0.88906, 0.75743)[n - 1L])
    } else {
      return(r / robustbase:::Qn.finite.c(n))
    }
  }
  parallelApply(m, 1, Qn)
}

if (Rcpp_global) {
  rowStatsCpp_global = tryCatch({
    qn0Symbol_global = getNativeSymbolInfo("Qn0", "robustbase")$address
    rowStatsCpp_global = TRUE
    medianWithoutHomozygousCheck <- function(x) {
      if (length(which(x > 0.3) > 10)) median(x[which(x > 0.3)]) else 0
    }
    rng = if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    set.seed(17)
    agree = TRUE
    for (n in c(2, 5, 12, 13, 50, 51)) {
      m = matrix(rnorm(300 * n, mean = 1, sd = 0.3), ncol = n)
      m[1:100,] = round(m[1:100,] * 4) / 4
      m[101:110,] = 0
      agree = agree && identical(rowQuantiles(m, 0.9), apply(m, 1, quantile, probs=0.9, names=FALSE)) &&
        identical(rowQuantiles(m, 0.5), apply(m, 1, quantile, probs=0.5, names=FALSE)) &&
        identical(rowMediansWithoutHomozygous(m), apply(m, 1, medianWithoutHomozygousCheck)) &&
        identical(rowQn(m), apply(m, 1, Qn))
    }
    if (is.null(rng)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", rng, envir = globalenv())
    if (!agree) print("The C++ row statistics differ from the R functions, using the slower R version.")
    agree
  }, error = function(e) {
    print(paste("The C++ row statistics can not be used, using the slower R version:", conditionMessage(e)))
    FALSE
  })
}

# ---------------------------------------------------------------------------------------------
# BAF files from VCFs. ClinCNV reads B-allele frequencies from <sample>.tsv in --bafFolder (the
# format written by helper_scripts/baf_extractor.py). When that file is missing, but the folder
# has a VCF of the sample, named <sample><suffix>.vcf / .vcf.gz / .gvcf / .gvcf.gz / .g.vcf /
# .g.vcf.gz (the suffix may be empty or start with ".", "_" or "-", e.g. Sample1_germline.vcf.gz),
# baf_extractor.py is run on it and writes <sample>.tsv. Without either the sample has no BAFs.
#   tumor-normal pair, both VCFs found: pair mode (sites heterozygous in the normal, tumor counts
#                                       from the tumor VCF at these sites)
#   otherwise, per sample:             vcf mode; heterozygous SNVs for a normal, all genotypes
#                                       for a tumor (tumor-only needs homozygous sites too)
# ---------------------------------------------------------------------------------------------
vcfExtensionsForBaf = c(".g.vcf.gz", ".gvcf.gz", ".vcf.gz", ".g.vcf", ".gvcf", ".vcf")

# VCF of one sample in the folder, or NULL. A file that also fits a longer sample name of the
# cohort (Sample1 vs. Sample10 or Sample1_T) belongs to that sample. If several files fit, the
# shortest suffix wins (Sample1.vcf.gz before Sample1_old.vcf.gz).
findVcfForBaf <- function(folder, sampleName, allSampleNames) {
  files = list.files(folder)
  lowerFiles = tolower(files)
  hasVcfExtension = Reduce(`|`, lapply(vcfExtensionsForBaf, function(e) endsWith(lowerFiles, e)))
  files = files[hasVcfExtension]
  if (length(files) == 0) return(NULL)
  stripExtension <- function(f) {
    for (e in vcfExtensionsForBaf) if (endsWith(tolower(f), e)) return(substr(f, 1, nchar(f) - nchar(e)))
    f
  }
  stems = vapply(files, stripExtension, "")
  fitsName <- function(stem, name) {
    stem == name | (startsWith(stem, name) & substr(stem, nchar(name) + 1, nchar(name) + 1) %in% c(".", "_", "-"))
  }
  candidates = which(vapply(stems, fitsName, TRUE, name = sampleName))
  longerNames = allSampleNames[nchar(allSampleNames) > nchar(sampleName) & startsWith(allSampleNames, sampleName)]
  if (length(longerNames) > 0) {
    candidates = candidates[!vapply(stems[candidates], function(s) any(vapply(longerNames, function(n) fitsName(s, n), TRUE)), TRUE)]
  }
  if (length(candidates) == 0) return(NULL)
  best = candidates[order(nchar(stems[candidates]), stems[candidates])][1]
  if (length(candidates) > 1) {
    print(paste("Several VCFs fit sample", sampleName, ":", paste(files[candidates], collapse=", "), "- using", files[best]))
  }
  file.path(folder, files[best])
}

runBafExtractor <- function(args, description) {
  python = Sys.which("python3")
  if (python == "") python = Sys.which("python")
  script = file.path(opt$folderWithScript, "helper_scripts", "baf_extractor.py")
  if (python == "" | !file.exists(script)) {
    print(paste("Can not create BAFs for", description, "- python3 or", script, "not found."))
    return(FALSE)
  }
  log = tryCatch(suppressWarnings(system2(python, c(shQuote(script), vapply(args, shQuote, "")), stdout=TRUE, stderr=TRUE)),
                 error = function(e) {attr(e, "status") = 1; conditionMessage(e)})
  status = attr(log, "status")
  if (!is.null(status) && status != 0) {
    print(paste("baf_extractor.py failed for", description, "- this sample is analysed without BAFs:"))
    print(tail(log, 5))
    return(FALSE)
  }
  TRUE
}

# pairs: data frame with tumor names in column 1 and normal names in column 2 (tumor-normal), or
# NULL; samples: names analysed without a pair (tumor-only). allSampleNames: every sample name of
# the cohort, to tell Sample1 from Sample10.
createMissingBafFiles <- function(bafFolder, pairs = NULL, samples = NULL, allSampleNames = c()) {
  tsvOf <- function(name) file.path(bafFolder, paste0(name, ".tsv"))
  allSampleNames = unique(c(allSampleNames, samples, if (!is.null(pairs)) c(pairs[,1], pairs[,2])))
  jobs = list()
  done = c()
  if (!is.null(pairs) && nrow(pairs) > 0) {
    for (i in 1:nrow(pairs)) {
      tumorName = pairs[i,1]; normalName = pairs[i,2]
      missing = c(tumor = !file.exists(tsvOf(tumorName)), normal = !file.exists(tsvOf(normalName)))
      if (!any(missing)) next
      tumorVcf = findVcfForBaf(bafFolder, tumorName, allSampleNames)
      normalVcf = findVcfForBaf(bafFolder, normalName, allSampleNames)
      if (!is.null(tumorVcf) & !is.null(normalVcf)) {
        jobs[[length(jobs) + 1]] = list(mode = "pair", tumor = tumorName, normal = normalName,
                                        tumorVcf = tumorVcf, normalVcf = normalVcf, missing = missing)
        done = c(done, tumorName, normalName)
      } else {
        if (missing["normal"] & !is.null(normalVcf) & !normalName %in% done)
          jobs[[length(jobs) + 1]] = list(mode = "vcf", sample = normalName, vcf = normalVcf, allGenotypes = FALSE)
        if (missing["tumor"] & !is.null(tumorVcf) & !tumorName %in% done)
          jobs[[length(jobs) + 1]] = list(mode = "vcf", sample = tumorName, vcf = tumorVcf, allGenotypes = TRUE)
        done = c(done, if (!is.null(normalVcf)) normalName, if (!is.null(tumorVcf)) tumorName)
      }
    }
  }
  for (sampleName in setdiff(samples, done)) {
    if (file.exists(tsvOf(sampleName))) next
    vcf = findVcfForBaf(bafFolder, sampleName, allSampleNames)
    if (!is.null(vcf)) jobs[[length(jobs) + 1]] = list(mode = "vcf", sample = sampleName, vcf = vcf, allGenotypes = TRUE)
  }
  if (length(jobs) == 0) return(invisible(0))
  print(paste("Creating", length(jobs), "missing BAF file(s) from VCFs in", bafFolder, "with baf_extractor.py.", Sys.time()))
  results = parallelLapply(jobs, function(job) {
    if (job$mode == "pair") {
      # a BAF file that already exists is kept: write that sample's output to a temporary file
      outs = c(tumor = tsvOf(job$tumor), normal = tsvOf(job$normal))
      for (k in names(outs)) if (!job$missing[k]) outs[k] = tempfile(fileext = ".tsv")
      print(paste("BAFs of pair", job$tumor, "/", job$normal, "from", basename(job$normalVcf), "and", basename(job$tumorVcf)))
      ok = runBafExtractor(c("pair", "--normal-vcf", job$normalVcf, "--tumor-vcf", job$tumorVcf,
                             "--normal-out", outs["normal"], "--tumor-out", outs["tumor"]),
                           paste(job$tumor, "/", job$normal))
      # a temporary output, or a half-written one of a failed run (it would be read next time)
      for (k in names(outs)) if (!job$missing[k] | !ok) unlink(c(outs[k], sub("\\.tsv$", "_baf.igv", outs[k])))
    } else {
      print(paste("BAFs of", job$sample, "from", basename(job$vcf)))
      ok = runBafExtractor(c("vcf", "--vcf", job$vcf, "--out", tsvOf(job$sample), if (job$allGenotypes) "--all-genotypes"),
                           job$sample)
      if (!ok) unlink(c(tsvOf(job$sample), file.path(bafFolder, paste0(job$sample, "_baf.igv"))))
    }
    ok
  })
  invisible(sum(unlist(results)))
}
