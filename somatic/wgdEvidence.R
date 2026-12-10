# Evidence for a whole genome duplication (WGD), written as one "##WGD evidence:" header line of the
# somatic output. Nothing here changes the calls.
#
# 1) SNV score. Somatic SNVs of the tumor (<tumor>_somatic.tsv in the BAF folder, written by
#    helper_scripts/baf_extractor.py --somatic-vcf) are used only here, never for calling.
#    In regions without a called CNA the tumor is 1/1 (no WGD) or 2/2 (WGD). With main clone purity P,
#    clonal SNVs of a 1/1 region sit at VAF P/2. In a 2/2 region with WGD purity p, SNVs that arose before
#    the doubling sit on 2 of 4 copies (VAF p/(1+p)) and later ones on 1 copy (VAF p/(2+2p)).
#    Both hypotheses are mixtures with fixed peak positions (from the purities ClinCNV inferred), the
#    same 1/v^2 subclonal tail below the clonal peak and a uniform noise component;
#    only the weights are fitted (EM). The score is the log-likelihood ratio (natural log) of the 2/2 model
#    over the 1/1 model; it is >= 0 because the 2/2 model only adds the multiplicity-2 peak.
#    A WGD tumor at purity p looks to a diploid model like a tumor whose main clone is split into two
#    halves (each tetraploid cell = two diploid "half cells"). When ClinCNV already reports a clone at
#    about half of the main clone, both hypotheses predict the same VAF peaks and the score stays near 0:
#    the SNVs cannot tell them apart. The score is large when the multiplicity-2 peak sits where no clone
#    of the diploid model can put an SNV.
# 2) Heuristics on the calls: fraction of the autosomes (targets) with major copy number >= 2 (Bielski et
#    al. 2018 call WGD when it is > 50%), fraction with LOH and the ploidy of the main clone.

wgdSnvScoreThreshold = 20
wgdLohThreshold = 0.5
wgdPloidyThreshold = 2.7
wgdHalfCloneTolerance = 0.05

readSomaticSNVs <- function(bafFolder, tumorName) {
  if (is.null(bafFolder)) return(NULL)
  fileName = file.path(bafFolder, paste0(tumorName, "_somatic.tsv"))
  if (!file.exists(fileName)) return(NULL)
  snvs = tryCatch(read.table(fileName, stringsAsFactors=F, sep="\t", header=F), error=function(e) NULL)
  if (is.null(snvs) || nrow(snvs) == 0) return(NULL)
  if (ncol(snvs) == 5) snvs = cbind(snvs[,1:3], paste(snvs[,1], snvs[,2], sep="_"), snvs[,4:5])
  snvs = snvs[,1:6]
  colnames(snvs) = c("chr", "start", "end", "id", "freq", "depth")
  snvs$chr = as.character(snvs$chr)
  noPrefix = !startsWith(snvs$chr, "chr")
  snvs$chr[noPrefix] = paste0("chr", snvs$chr[noPrefix])
  snvs$freq = suppressWarnings(as.numeric(snvs$freq))
  snvs$depth = suppressWarnings(as.numeric(snvs$depth))
  snvs = snvs[which(!is.na(snvs$freq) & !is.na(snvs$depth)),]
  return(snvs)
}

# log of a beta-binomial probability with mean v and overdispersion rho
logBetaBinom <- function(k, n, v, rho=0.01) {
  v = min(max(v, 0.001), 0.999)
  s = 1 / rho - 1
  lchoose(n, k) + lbeta(k + v * s, n - k + (1 - v) * s) - lbeta(v * s, (1 - v) * s)
}

# per-SNV log-likelihoods of the components, columns: peaks, subclonal tail, noise.
# Subclonal SNVs: a neutral-evolution tail, VAF density proportional to 1/v^2 on (0.03, upper)
# (Williams et al. 2016), the same in both models so that only the clonal peaks decide.
componentLogLikeliks <- function(k, n, peaks, upper) {
  peaks = unique(round(peaks[peaks > 0.005 & peaks < 1], 4))
  cols = lapply(peaks, function(v) logBetaBinom(k, n, v))
  if (upper > 0.04) {
    grid = seq(0.03, upper, length.out=60)
    weights = 1 / grid**2
    weights = weights / sum(weights)
    tail = sapply(grid, function(v) dbinom(k, n, v)) %*% weights
    cols[[length(cols) + 1]] = log(pmax(as.numeric(tail), 10**-300))
  }
  cols[[length(cols) + 1]] = -log(n + 1)
  do.call(cbind, cols)
}

# maximum log-likelihood of a mixture with fixed components, weights by EM
mixtureLogLik <- function(logLiks, iterations=300) {
  m = ncol(logLiks)
  w = rep(1 / m, m)
  shift = apply(logLiks, 1, max)
  liks = exp(logLiks - shift)
  for (it in 1:iterations) {
    weighted = liks * rep(w, each=nrow(liks))
    total = rowSums(weighted)
    w = colSums(weighted / total) / nrow(liks)
  }
  weighted = liks * rep(w, each=nrow(liks))
  list(loglik = sum(log(rowSums(weighted)) + shift), weights = w)
}

# SNVs of autosomal regions without a called CNA
selectNeutralSNVs <- function(snvs, calls) {
  keep = snvs$chr %in% paste0("chr", 1:22) & snvs$depth >= 20 & snvs$freq > 0
  if (!is.null(calls) && nrow(calls) > 0) {
    for (i in 1:nrow(calls)) {
      inside = snvs$chr == calls$chr[i] & snvs$start >= calls$start[i] & snvs$start <= calls$end[i]
      keep[inside] = F
    }
  }
  snvs[which(keep),]
}

# calls: data.frame chr, start, end, major, minor, clonality (cell fractions); clones: tumor clones
# (cell fractions); wgdMode: was the run made with --WGD (then the main clone p is turned into the
# diploid reading 2p/(1+p), so that both runs are scored the same way).
# x = P/2: VAF of a clonal SNV on one copy of a 1/1 region (the diploid reading's clonal peak).
# 1/1 model: peak at x, subclonal tail below x, noise.
# 2/2 models (the same plus one peak):
#   - peak at x/2: WGD of purity P/(2-P). ClinCNV's main clone P is then 2p/(1+p): pre-WGD SNVs (2 of 4
#     copies) sit at x, post-WGD SNVs (1 of 4) at x/2. This is how WGD tumors are usually fitted without
#     --WGD: coverage and BAF then need a clone at about P/2, and a diploid subclone at exactly half of the
#     main clone would give the same peak.
#   - peak at 2x (only P < 0.5): WGD of purity P/(1-P) with ClinCNV's main clone at p/(1+p); the pre-WGD
#     SNVs sit at 2x = P, where no clone of a diploid model can put a clonal SNV of a CN-neutral region.
# The score is the log-likelihood ratio of the better 2/2 model over the 1/1 model (>= 0).
wgdSnvScore <- function(snvs, calls, clones, wgdMode) {
  clones = sort(unique(clones[clones > 0]), decreasing=T)
  if (is.null(snvs) || length(clones) == 0) return(NULL)
  neutral = selectNeutralSNVs(snvs, calls)
  if (nrow(neutral) < 10) return(list(score=NA, n=nrow(neutral)))
  n = round(neutral$depth)
  k = round(neutral$freq * neutral$depth)
  P = clones[1]
  subclones = clones[-1]
  if (wgdMode) {
    # diploid reading of a --WGD run: main clone 2p/(1+p), post-WGD subclones f at f/(1+p)
    subclones = subclones / (1 + P)
    P = 2 * P / (1 + P)
  }
  x = P / 2
  # subclones found by ClinCNV get their own peak in both models, except a clone at about half of the
  # main clone: that one is the WGD reading itself
  subPeaks = subclones[abs(subclones / P - 0.5) > wgdHalfCloneTolerance] / 2
  h1 = mixtureLogLik(componentLogLikeliks(k, n, c(x, subPeaks), x))
  half = mixtureLogLik(componentLogLikeliks(k, n, c(x / 2, x, subPeaks), x))
  result = list(score=half$loglik - h1$loglik, n=nrow(neutral), peak=x / 2, nAtPeak=round(half$weights[1] * nrow(neutral)), x=x)
  if (P < 0.5) {
    double = mixtureLogLik(componentLogLikeliks(k, n, c(2 * x, x, subPeaks), x))
    if (double$loglik - h1$loglik > result$score) {
      result = list(score=double$loglik - h1$loglik, n=nrow(neutral), peak=2 * x, nAtPeak=round(double$weights[1] * nrow(neutral)), x=x)
    }
  }
  return(result)
}

# A WGD tumor at purity p usually looks to the diploid model like a main clone at
# 2p/(1+p) with a subclone at half of it (each tetraploid cell = two diploid "half cells"). Coverage, BAF
# and SNV VAFs are then the same for both readings, so only this hint is reported.
wgdHalfCloneHint <- function(clones) {
  clones = sort(unique(clones[clones > 0]), decreasing=T)
  if (length(clones) < 2) return(NULL)
  ratios = clones[-1] / clones[1]
  best = which.min(abs(ratios - 0.5))
  if (abs(ratios[best] - 0.5) > wgdHalfCloneTolerance) return(NULL)
  P = clones[1]
  return(paste0("clone ", clones[best + 1], " is ", round(ratios[best], 2), " of the main clone ", P,
                ", which is also how a WGD tumor of purity ", round(P / (2 - P), 3), " looks without --WGD (coverage and BAF can not tell the two apart)"))
}

# fractions of autosomal targets with major CN >= 2 and with LOH, and the ploidy of the tumor (main clone)
wgdCallHeuristics <- function(calls, bed, wgdMode) {
  autosomal = which(bed[,1] %in% paste0("chr", 1:22))
  baseline = ifelse(wgdMode, 2, 1)
  major = rep(baseline, length(autosomal))
  minor = rep(baseline, length(autosomal))
  if (!is.null(calls) && nrow(calls) > 0) {
    bedChr = bed[autosomal,1]
    bedStart = as.numeric(bed[autosomal,2])
    bedEnd = as.numeric(bed[autosomal,3])
    for (i in 1:nrow(calls)) {
      inside = which(bedChr == calls$chr[i] & bedStart >= calls$start[i] & bedEnd <= calls$end[i])
      major[inside] = pmax(calls$major[i], calls$minor[i])
      minor[inside] = pmin(calls$major[i], calls$minor[i])
    }
  }
  list(mcn2 = mean(major >= 2), loh = mean(minor == 0 & major > 0), ploidy = mean(major + minor))
}

wgdEvidenceLine <- function(snvs, calls, clones, bed, wgdMode, snvFileName) {
  heur = wgdCallHeuristics(calls, bed, wgdMode)
  snvResult = tryCatch(wgdSnvScore(snvs, calls, clones, wgdMode), error=function(e) {print(paste("WGD SNV score failed:", e)); NULL})
  parts = c()
  strongSnv = F
  if (is.null(snvs)) {
    parts = c(parts, paste0("SNV score 2/2 vs 1/1 baseline: NA (no somatic SNVs, expected in ", snvFileName, ")"))
  } else if (is.null(snvResult) || is.na(snvResult$score)) {
    parts = c(parts, paste0("SNV score 2/2 vs 1/1 baseline: NA (", ifelse(is.null(snvResult), 0, snvResult$n), " somatic SNVs in CN-neutral regions, at least 10 needed)"))
  } else {
    strongSnv = snvResult$score >= wgdSnvScoreThreshold
    parts = c(parts, paste0("SNV score 2/2 vs 1/1 baseline: ", round(snvResult$score, 2), " (log-likelihood ratio; ", snvResult$n,
                            " somatic SNVs in CN-neutral regions, clonal peak at VAF ", round(snvResult$x, 3), ", ", snvResult$nAtPeak,
                            " SNVs in the extra WGD peak at VAF ", round(snvResult$peak, 3), "; >= ", wgdSnvScoreThreshold, " is strong evidence for 2/2)"))
  }
  if (!wgdMode) {
    hint = wgdHalfCloneHint(clones)
    if (!is.null(hint)) parts = c(parts, hint)
  }
  bielski = heur$mcn2 > 0.5
  parts = c(parts, paste0("Bielski et al. 2018 (major CN >= 2 on > 50% of the autosomes): ", round(heur$mcn2, 3), ifelse(bielski, " - met", " - not met")))
  parts = c(parts, paste0("LOH fraction: ", round(heur$loh, 3), " (> ", wgdLohThreshold, " hints at WGD)"))
  parts = c(parts, paste0("ploidy: ", round(heur$ploidy, 2), " (> ", wgdPloidyThreshold, " hints at WGD)"))
  line = paste0("##WGD evidence (baseline ", ifelse(wgdMode, "2/2, run with --WGD", "1/1"), "): ", paste(parts, collapse="; "))
  if (!wgdMode) {
    if (bielski) {
      line = paste0(line, "; the calls already describe a genome-doubled tumor (a diploid region was used as baseline)")
    } else if (strongSnv | heur$loh > wgdLohThreshold | heur$ploidy > wgdPloidyThreshold) {
      line = paste0(line, "; whole genome duplication is suspected, try to rerun with WGD flag!")
    }
  }
  return(line)
}

# cell fraction of a clone from the purity of a --WGD state (a state at purity f' is normalised by 1 + f'
# instead of 1 + P, see somaticSolver.R): f = f' (1 + P) / (1 + f')
wgdCellFraction <- function(purityOfState, mainPurity) {
  ifelse(purityOfState > 0, purityOfState * (1 + mainPurity) / (1 + purityOfState), purityOfState)
}
