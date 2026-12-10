# Diploid baseline: BAF arm filter (2026-12-10)

Tumor-normal mode looks for the diploid baseline among chromosome arms whose BAF is unchanged in the tumor (`determineAllowedChroms`, `somatic/bafSegmentation.R`), then `find_baseline_level` clusters the median log ratios of those arms and, with `--shiftToTry 1`, takes the lowest cluster that holds more than 10% of them.

**Bug.** The arms that pass the BAF test were topped up with the next best ones, up to the 6 best: `evaluated > pvalueShift & evaluated < sort(evaluated)[6]`. When 6 or more arms passed, the 6th smallest score was itself a passing score, nothing lay in between, and the "fewer than 3" fallback replaced the set with all arms. So the BAF filter was dropped exactly when it worked best, in every simulated tumor. In tumors where 1/0 arms make up more than 10% of the arms (recurrent arm losses plus random ones), the lowest cluster was a 1/0 level, and the real 1/1 arms were called 2/2 (ploidy 2.6-4, target precision ~0.3). Example TN03 (hard cohort below): clusters at -0.784 (11%: chr11p, chr11q, chr13q, chr18p, all 1/0 at purity 0.83) and -0.002 (66%, the real 1/1); -0.784 was taken although 30 arms passed the BAF test and the 1/0 arms failed it (99-100% of SNVs significant).

**Fix.** All arms are used only if the passing arms plus the next best ones are fewer than 3 together. Tumors without any unaffected arm still need manual help (`--guideBaseline`, `--shiftToTry`).

## Before / after

Tumor-normal, 25 pairs each (`sim40`: 40 pairs), cohorts as in [systematic_noise_removal_performance.md](systematic_noise_removal_performance.md). "Wrong baseline" = tumors with target precision < 0.7. Event recall and CN from `compare_simulation.py`; clone structure: number of clones right and each within 0.05.

| cohort | wrong baseline | target sens. | target prec. | event recall | CN correct | right clone structure |
|---|---|---|---|---|---|---|
| sim40 (random CNAs, 3 clones), before | - | 0.976 | 0.993 | 0.979 | 0.963 | 32/40 |
| sim40, after | - | 0.983 | 0.991 | 0.985 | 0.973 | 32/40 |
| hard, noise-free, before | 7 | 0.982 | 0.610 | 0.945 | 0.791 | 16/25 |
| hard, noise-free, after | 0 | 0.984 | 0.996 | 0.947 | 0.976 | 20/25 |
| hard, noisy, before | 6 | 0.960 | 0.642 | 0.860 | 0.771 | 15/25 |
| hard, noisy, after | 0 | 0.958 | 0.991 | 0.843 | 0.950 | 19/25 |
| hard, noisy, `--denoise`, before | 7 | 0.977 | 0.612 | 0.922 | 0.749 | 15/25 |
| hard, noisy, `--denoise`, after | 0 | 0.978 | 0.993 | 0.930 | 0.944 | 19/25 |
| realistic, noise-free, before | 3 | 0.985 | 0.720 | 0.957 | 0.885 | 21/25 |
| realistic, noise-free, after | 0 | 0.983 | 0.996 | 0.956 | 0.974 | 21/25 |
| realistic, noisy, before | 2 | 0.953 | 0.791 | 0.875 | 0.905 | 18/25 |
| realistic, noisy, after | 0 | 0.949 | 0.988 | 0.866 | 0.959 | 17/25 |
| realistic, noisy, `--denoise`, before | 2 | 0.978 | 0.794 | 0.944 | 0.896 | 17/25 |
| realistic, noisy, `--denoise`, after | 0 | 0.978 | 0.989 | 0.944 | 0.958 | 18/25 |

The full-run numbers in [systematic_noise_removal_performance.md](systematic_noise_removal_performance.md) are measured with this fix.
