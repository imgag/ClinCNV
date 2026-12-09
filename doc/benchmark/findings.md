## Findings

Run on 2026-12-09 with the new defaults (`--minimumPurity 20`, `--minimumClone 0.15`). Data: `simulate_cohorts.py --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2`.

- **Calls are reliable.** 98% of CNAs are found and target precision is 0.993. The earlier failure (whole-arm LOH at clonality 0.1 on most arms of one sample) is gone, because clones below 0.15 are no longer in the model.
- **Purity is reliable.** Main-clone purity correlates at r = 0.996 with the truth, and 39 of 40 samples are within 0.05. All 18 single-clone tumors get exactly one clone.
- **Subclones are the weak point.** 9 of 11 two-clone tumors get the right structure, but only 1 of 11 three-clone tumors does. Two patterns:
  - The middle clone (e.g. 0.50 between 0.91 and 0.29) is usually merged into a neighbour: TN02, TN05, TN17, TN35, TN01.
  - Clones below 0.2 (TN01, TN16, TN21, TN39) and subclones of low-purity tumors (TN24: 0.23 next to 0.55) are not inferred. Their CNAs are visible in coverage and BAF (see the TN24 view) but are not called.
- **A missed clone causes copy-number errors.** When a CNA's clone is not inferred, it is called at a neighbouring clonality with a different copy number (2/2 as 4/3 or 5/4, 3/1 as 2/1). That happens to 47% of such CNAs (28 of 60) but to only 4% of CNAs whose clone was inferred (33 of 838).
- **One spurious clone:** TN13 gets an extra 0.15 clone, made of a false LOH on chr17.
- The per-subclone correlation in the summary is low because a missed subclone is matched to the nearest inferred clonality, usually the main clone. The "Every true clone" plot shows this.

Possible next steps (not done): lower `--clonePenalty` for 3-clone tumors, or add a second clone search restricted to CNAs that fit poorly.
