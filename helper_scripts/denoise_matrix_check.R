# Quick check, without running ClinCNV, of how much CNA signal the two --denoise procedures keep.
# Works on a cohort from simulate_cohorts.py with --arm-cnas / --recurrent-arms / --recurrent-focal,
# simulated twice with the same seed: once with systematic noise (--somatic-noise-factors and/or
# --tumor-batch-sd) and once without. For tumor-only, simulate with --cohorts tumor_only only, so
# that both versions have the same CNAs.
#
#   Rscript helper_scripts/denoise_matrix_check.R <sim_noisy> <sim_clean> tumor_normal|tumor_only [dump_dir]
#
# With dump_dir, the log2 ratios (noise-free, noisy, noisy after the CNA-safe denoising, noisy after
# robust PCA k=1) and the per-CNA medians are written there for helper_scripts/denoise_plots.py.
#
# Coverage is normalised roughly as ClinCNV does (sample median, then per region the median of the
# normals; autosomes only). For each truth CNA the median log2 ratio (tumor-normal: tumor vs its
# normal, tumor-only: tumor vs the median of the normals) is compared with the same value on the
# noise-free cohort. "kept" = median ratio of the two (1 = signal untouched), "off" = fraction of
# CNAs whose value moved by more than half of the true one. "noise" = median per-sample Qn of the
# log2 ratio outside CNAs.
# Robust PCA (germline --denoise) is shown for lambda multipliers 1 and 2, the CNA-safe version
# (tumor-normal and tumor-only --denoise) as used by clinCNV.R.

suppressMessages({library(robustbase); library(data.table); library(MASS)})
args = commandArgs(trailingOnly = TRUE)
simNoisy = args[1]; simClean = args[2]; mode = args[3]
dumpDir = if (length(args) > 3) args[4] else NULL
thisFile = sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
Rcpp_global = FALSE
suppressMessages(source(file.path(dirname(thisFile), "..", "generalHelpers.R")))

readCov = function(f) { d = fread(f); list(bed = as.data.frame(d[,1:3]), m = as.matrix(d[,-(1:3)])) }
prepare = function(sim, keep = NULL) {
  if (mode == "tumor_normal") {
    n = readCov(file.path(sim, "tumor_normal/normal.cov")); t = readCov(file.path(sim, "tumor_normal/tumor.cov"))
    m = cbind(n$m, t$m); bed = n$bed
  } else {
    x = readCov(file.path(sim, "tumor_only/normal.cov")); m = x$m; bed = x$bed
  }
  autosomes = !bed[,1] %in% c("chrX", "chrY")
  m = m[autosomes,]; bed = bed[autosomes,]
  m = sweep(m, 2, apply(m, 2, median), "/")
  normals = grepl("_N$", colnames(m))
  if (!any(normals)) normals = rep(TRUE, ncol(m))  # tumor-only with a tumor background
  med = apply(m[, normals], 1, median)
  if (is.null(keep)) keep = med > 0.3  # the same regions for the noise-free cohort
  list(cov = sweep(m[keep,], 1, med[keep], "/"), bed = bed[keep,], keep = keep)
}
noisy = prepare(simNoisy); clean = prepare(simClean, noisy$keep)
bed = noisy$bed

logRatio = function(cov) {
  X = log2(pmax(cov, 1e-3))
  if (mode == "tumor_normal") {
    p = read.table(file.path(simNoisy, "tumor_normal/pairs.txt"), sep = ",")
    L = sapply(1:nrow(p), function(i) X[, p[i,1]] - X[, p[i,2]]); colnames(L) = p[,1]; L
  } else X[, grepl("_T$", colnames(X)), drop = F]
}
truth = read.table(file.path(simNoisy, mode, "truth_cnvs.tsv"), header = T, sep = "\t")
truth = truth[truth$origin == "somatic",]
largeFile = file.path(simNoisy, mode, "truth_large_events.tsv")
large = if (file.exists(largeFile)) read.table(largeFile, header = T, sep = "\t") else data.frame(sample = character(0), chr = character(0), start = numeric(0), kind = character(0))
key = paste(truth$sample, truth$chr, truth$start)
largeKey = paste(large$sample, large$chr, large$start)
truth$kind = ifelse(key %in% largeKey, large$kind[match(key, largeKey)], ifelse(truth$n_targets <= 16, "focal", "long"))
cat("CNAs per kind:", paste(names(table(truth$kind)), table(truth$kind)), "\n")

Lref = logRatio(clean$cov)
evaluate = function(name, cov) {
  L = logRatio(cov)
  altered = matrix(F, nrow(L), ncol(L), dimnames = dimnames(L))
  rows = list()
  for (e in 1:nrow(truth)) {
    s = truth$sample[e]; if (!s %in% colnames(L)) next
    i = which(bed[,1] == truth$chr[e] & bed[,2] >= truth$start[e] & bed[,3] <= truth$end[e])
    if (length(i) == 0) next
    altered[i, s] = T
    rows[[length(rows) + 1]] = data.frame(kind = truth$kind[e], ref = median(Lref[i, s]), val = median(L[i, s]),
                                          tumor = s, chr = truth$chr[e], start = truth$start[e], end = truth$end[e],
                                          expected = log2(((1 - truth$cell_fraction[e]) * 2 + truth$cell_fraction[e] * truth$total_cn[e]) / 2))
  }
  ev = do.call(rbind, rows)
  if (!is.null(dumpDir)) {
    dir.create(dumpDir, showWarnings = FALSE, recursive = TRUE)
    tag = gsub("[^a-z0-9]+", "_", tolower(name))
    fwrite(ev, file.path(dumpDir, paste0("cna_", tag, ".tsv")), sep = "\t")
    fwrite(data.table(chr = bed[,1], start = bed[,2], round(L, 4)), file.path(dumpDir, paste0("lfc_", tag, ".tsv.gz")), sep = "\t")
  }
  ev = ev[abs(ev$ref) > 0.05,]
  noise = median(sapply(1:ncol(L), function(j) { x = L[!altered[,j], j]; Qn(x - median(x)) }))
  kept = tapply(ev$val / ev$ref, ev$kind, median)
  off = tapply(abs(ev$val - ev$ref) > 0.5 * pmax(abs(ev$ref), 0.1), ev$kind, mean)
  cat(sprintf("%-28s noise %.3f | kept: %s | off: %s\n", name, noise,
              paste(names(kept), round(kept, 2), collapse = " "), paste(names(off), round(off, 2), collapse = " ")))
}
rpca = function(cov, k) {
  # as germline --denoise k (denoise_input_matrix on autosomes)
  out = suppressMessages(remove_batch_effects(cov, k = k, pseudo_count = 0.01, row_baselines = median(cov)))
  dimnames(out) = dimnames(cov); out
}
evaluate("noise-free", clean$cov)
evaluate("noisy, no denoising", noisy$cov)
for (k in c(1, 2)) evaluate(paste0("noisy, robust PCA k=", k), rpca(noisy$cov, k))
evaluate("noise-free, robust PCA k=1", rpca(clean$cov, 1))
if (!is.null(dumpDir)) {  # truth per target for the plots
  tt = truth[, c("sample", "chr", "start", "end", "major_cn", "minor_cn", "cell_fraction", "kind")]
  fwrite(tt, file.path(dumpDir, "truth.tsv"), sep = "\t")
}
evaluate("noisy, CNA-safe", denoise_somatic_matrix(bed, noisy$cov)$coverage)
evaluate("noise-free, CNA-safe", denoise_somatic_matrix(bed, clean$cov)$coverage)
