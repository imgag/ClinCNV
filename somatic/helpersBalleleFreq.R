
likelihoodOfSNV <- function(a, b, p, overdispersionValue) {
  
  if (is.na(overdispersionValue)) {
    value = dbinom(a, size=b, prob=p)
  } else{
    varBinom = p * (1-p) * b * overdispersionValue
    dist = (a - p * b) / sqrt(varBinom)
    value = return_likelik(dist)
  }
    
  if (is.nan(value) | value < 10**-15) return(10**-15)
  return((value))
}


passPropTest <- function(numOne, numTwo, refOne, refTwo) {
  matrixToTest <- matrix(c(numOne, refOne, numTwo, refTwo), nrow = 2)
  pval=0.0
  if (sum(matrixToTest <= 10) > 0) {
    pval=fisher.test(matrixToTest)$p.value
    return(pval)
  } else {
    
    pval=prop.test(matrixToTest)$p.value
    return(pval)
  }
}

passPropTestVarCorrection <- function(numOne, numTwo, refOne, refTwo, overdispNorm, overdispTumo) {
  pa = numOne / (refOne + numOne)
  pb = numTwo / (refTwo + numTwo)
  overallProp = (numOne + numTwo) / (refOne + refTwo + numOne + numTwo)
  commonVariance = ( (overallProp * (1 - overallProp) * overdispNorm + overallProp * (1 - overallProp) * overdispTumo) / 2 ) 
  z = (pa - pb) / sqrt(  commonVariance * ( 1 / (refOne + numOne) + 1 /  (refTwo + numTwo))  )
  
  pval = 2 * pnorm( -abs(z))
  return(pval)
}






determineHeterozygousPositions <- function(freq, depth, probAB=0.48, threshold = 0.01) {
  if (freq < probAB - 0.1 | freq > probAB + 0.1) return(F)
  prob = pbinom(round(freq * depth), prob=probAB, size=depth)
  if (is.na(prob)) {
    print("NA in B-allele")
    print(freq)
    print(depth)
    return(F)
  }
  if ((prob > threshold & prob < 1 - threshold)) {
    return(T)
  } else {
    return(F)
  }
}



determineHeterozygousPositionsOverdispersed <- function(freq, depth, probAB=0.48, overdispersionFactors) {
  if (freq < probAB - 0.1 | freq > probAB + 0.1) return(F)
  standardDeviation = sqrt(probAB * (1 - probAB) * depth * overdispersionFactors)
  prob = 2 * pnorm( -abs(round(freq * depth) - round(probAB * depth)) / standardDeviation)
  if (is.na(prob)) {
    print("NA in B-allele")
    print(freq)
    print(depth)
    return(F)
  }
  if ((prob > 0.05)) {
    return(T)
  } else {
    return(F)
  }
}



fillInPList = function(value, depth, probs, overdispersionValue) {
  pList = list()
  distances = abs(probs - value / depth)
  startingCoords = which.min(distances)
  pList[[as.character(probs[startingCoords])]] = likelihoodOfSNV(value, depth, probs[startingCoords], overdispersionValue)
  mimimumLikelik = 10**-15
  thresholdForComparison = 10**-14
  if (startingCoords < length(probs)) {
    meaningful = T
    for (i in (startingCoords + 1):length(probs)) {
      if (meaningful) {
        likelik = likelihoodOfSNV(value, depth, probs[i], overdispersionValue)
      } else {
        likelik = mimimumLikelik
      }
      pList[[as.character(probs[i])]] = likelik
      if (likelik < thresholdForComparison) {
        meaningful = F
      }
    }
  }
  if (startingCoords > 1) {
    meaningful = T
    for (i in startingCoords:1) {
      if (meaningful) {
        likelik = likelihoodOfSNV(value, depth, probs[i], overdispersionValue)
      } else {
        likelik = mimimumLikelik
      }
      pList[[as.character(probs[i])]] = likelik
      if (likelik < thresholdForComparison) {
        meaningful = F
      }
    }
  }
  return(pList)
}


# fillInPList for many SNVs at once: row i, column j holds the value that
# fillInPList(values[i], depths[i], probs, overdispersionValues[i]) gives for probs[j].
# As there, likelihoods are taken from the expected BAF closest to the observed one
# outwards, and once one drops below 1e-14 all values further out in that direction
# are set to 1e-15. Same arithmetic as likelihoodOfSNV, element by element.
fillInPListMatrix = function(values, depths, probs, overdispersionValues) {
  nSNV = length(values)
  nP = length(probs)
  pMatrix = matrix(probs, nrow=nSNV, ncol=nP, byrow=T)
  valuesMatrix = matrix(values, nrow=nSNV, ncol=nP)
  depthsMatrix = matrix(depths, nrow=nSNV, ncol=nP)
  likeliks = matrix(0, nrow=nSNV, ncol=nP)
  withoutOverdispersion = is.na(overdispersionValues)
  if (any(withoutOverdispersion)) {
    rowsNA = which(withoutOverdispersion)
    likeliks[rowsNA,] = dbinom(valuesMatrix[rowsNA,,drop=F], size=depthsMatrix[rowsNA,,drop=F], prob=pMatrix[rowsNA,,drop=F])
  }
  if (any(!withoutOverdispersion)) {
    rowsOD = which(!withoutOverdispersion)
    p = pMatrix[rowsOD,,drop=F]
    b = depthsMatrix[rowsOD,,drop=F]
    varBinom = p * (1-p) * b * overdispersionValues[rowsOD]
    dist = (valuesMatrix[rowsOD,,drop=F] - p * b) / sqrt(varBinom)
    likeliks[rowsOD,] = return_likelik(dist)
  }
  likeliks[is.na(likeliks) | likeliks < 10**-15] = 10**-15
  
  mimimumLikelik = 10**-15
  thresholdForComparison = 10**-14
  # which.min of abs(probs - value / depth) for every SNV (first minimum on ties)
  ratios = values / depths
  startingCoords = rep(1L, nSNV)
  minDistance = abs(probs[1] - ratios)
  for (j in seq_len(nP)[-1]) {
    distance = abs(probs[j] - ratios)
    closer = which(distance < minDistance)
    startingCoords[closer] = j
    minDistance[closer] = distance[closer]
  }
  belowThreshold = likeliks < thresholdForComparison
  stopped = rep(F, nSNV)
  for (j in seq_len(nP)) {
    active = j > startingCoords
    likeliks[active & stopped, j] = mimimumLikelik
    stopped = stopped | (active & belowThreshold[,j])
  }
  stopped = rep(F, nSNV)
  for (j in rev(seq_len(nP))) {
    active = j <= startingCoords
    likeliks[active & stopped, j] = mimimumLikelik
    stopped = stopped | (active & belowThreshold[,j])
  }
  likeliks
}





extractVariancesFromBAF <- function(bafTable, expectedValue) {
  freqs = as.numeric(bafTable[,5])
  depths = as.numeric(bafTable[,6])
  pbinoms <- sapply(1:length(freqs), function(i) {determineHeterozygousPositions(freqs[i], depths[i], expectedValue, 0.005)})
  depths = depths[which(pbinoms == T)]
  freqs = freqs[which(pbinoms == T)]
  if (length(depths) <= 100) {
    return(cbind(rep(1, length(depths)), depths))
  }
  
  clustering = densityMclust(freqs, modelNames=c("E"))
  dists <- (abs(clustering$parameters$mean - expectedValue))
  sortedDists <- sort(dists)
  if (length(dists) == 1) {
    clustersToUse = 1
  } else {
    for (i in 2:length(dists)) {
      clustersToUse = which(dists < sortedDists[i])
      if (length(which(clustering$classification %in% clustersToUse)) > 100 & sortedDists[i] > 0.025) {
        break
      }
    }
  }
  forEstimation = which(clustering$classification %in% clustersToUse)
  forEstimationFreqs = freqs[forEstimation]
  forEstimationDepths = depths[forEstimation]
  orderOfDepths = order(forEstimationDepths)
  forEstimationFreqs = forEstimationFreqs[orderOfDepths]
  forEstimationDepths = forEstimationDepths[orderOfDepths]
  if (length(forEstimationFreqs) < 100) {
    return(cbind(rep(1, length(depths)), depths))
  } else {
    vecOfSDs <- rep(0, length(forEstimationFreqs))
    rollingLength = min(30, round(length(forEstimationFreqs) / 10))
    overdispersion = rep(0, length(forEstimationFreqs))
    for (i in 1:length(vecOfSDs)) {
      if (length(which(abs(forEstimationDepths - forEstimationDepths[i]) < 0.001)) > 50) {
        vecOfSDs[i] = Qn(forEstimationFreqs[which(abs(forEstimationDepths - forEstimationDepths[i]) < 0.001)])
      } else {
        vecOfSDs[i] = Qn(forEstimationFreqs[max(1,i-rollingLength):min(length(vecOfSDs), i+rollingLength)] * forEstimationDepths[i]) ** 2
      }
      varPredictedByBinom = forEstimationDepths[i] * expectedValue * (1 - expectedValue)
      overdispersion[i] = (vecOfSDs[i]) / varPredictedByBinom
    }
    overdispersion[which(overdispersion < 1)] = 1
    overdispersion[which(overdispersion >4)] = 4
    return(cbind(overdispersion, forEstimationDepths))
  }
}













whichPTouseNew = function(purities, majorBAF, minorBAF, multiplierOfSNVsDueToMapping, degreeOfRoughness) {
  multiplierDueToMapping = multiplierOfSNVsDueToMapping / 0.5
  whichPUsed = list()
  roundUpToDegree = function(num, digits) {
    round(num * digits) / digits
  }
  
  upperThreshold = 0.99
  lowerThreshold = 0.01

  for (j in 1:length(majorBAF)) {
    probs = c()
    pUsed1 = max(lowerThreshold, min(roundUpToDegree(multiplierDueToMapping *  (majorBAF[j]) / (majorBAF[j] + minorBAF[j]), digits=degreeOfRoughness), upperThreshold))
    pUsed2 = max(lowerThreshold, min(roundUpToDegree(multiplierDueToMapping *  (minorBAF[j]) / (majorBAF[j] + minorBAF[j]), digits=degreeOfRoughness), upperThreshold))
    pUsed3 = NULL
    pUsed4 = NULL
    if (minorBAF[j] == 0 & purities[j] > 0.9) {
      pUsed3 = upperThreshold
      pUsed4 = lowerThreshold
    }
    if (is.na(pUsed1) | is.na(pUsed2)) {
      print(j)
    }
    if (pUsed2 > 1 | pUsed1 > 1) {
      print(j)
    }
    whichProbUsed = c()
    if (!is.null(pUsed1)) {
      probs <- c(probs, pUsed1)
      whichProbUsed <- c(whichProbUsed, pUsed1)
    }
    if (!is.null(pUsed2)) {
      probs <- c(probs, pUsed2)
      whichProbUsed <- c(whichProbUsed, pUsed2)
    }
    if (!is.null(pUsed3)) {
      probs <- c(probs, pUsed3)
      whichProbUsed <- c(whichProbUsed, pUsed3)
    }
    if (!is.null(pUsed4)) {
      probs <- c(probs, pUsed4)
      whichProbUsed <- c(whichProbUsed, pUsed4)
    }
    whichPUsed[[j]] = whichProbUsed
  }

  return(whichPUsed)
}
