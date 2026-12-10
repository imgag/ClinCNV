#!/usr/bin/env python3
"""Compare ClinCNV output on cohorts from simulate_cohorts.py with the truth.

Usage:
  python3 helper_scripts/compare_simulation.py --sim sim --mode germline     --res res_germline
  python3 helper_scripts/compare_simulation.py --sim sim --mode tumor_normal --res res_tn
  python3 helper_scripts/compare_simulation.py --sim sim --mode tumor_only   --res res_to

Everything is evaluated on the level of bed targets:
  * target sensitivity: truly altered targets covered by any call
  * target precision:   called targets that are truly altered
  * event recall:       truth events with >= 50% of targets covered by calls
  * CN accuracy:        among detected events, the call covering most targets
                        has the true total CN (germline, tumor-only: rounded)
  * clonality:          for somatic events, |called clonality - true fraction|
Per-sample purity/clonality: true cell fractions vs. the clonality list in the
CNAs file header (tumor-normal) or the set of Purity values of calls
(tumor-only, weighted by called length).
"""

import argparse
import csv
import glob
import os
import sys
from collections import defaultdict

import numpy as np


def read_bed(path):
    chroms, starts, ends = [], [], []
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            chroms.append(f[0]); starts.append(int(f[1])); ends.append(int(f[2]))
    chroms = np.array(chroms); starts = np.array(starts); ends = np.array(ends)
    return chroms, starts, ends


def targets_in(bed, chrom, start, end):
    chroms, starts, ends = bed
    return np.where((chroms == chrom) & (starts >= start - 1) & (ends <= end + 1))[0]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_calls(path):
    header, rows = [], []
    with open(path) as fh:
        lines = fh.read().splitlines()
    body = [l for l in lines if not l.startswith("##")]
    header = [l for l in lines if l.startswith("##")]
    if not body:
        return header, []
    cols = body[0].lstrip("#").split("\t")
    for l in body[1:]:
        if l.strip():
            rows.append(dict(zip(cols, l.split("\t"))))
    return header, rows


def result_file(res, mode, sample, pair=None):
    if mode == "germline":
        return os.path.join(res, "normal", sample, sample + "_cnvs.tsv")
    if mode == "tumor_only":
        return os.path.join(res, "tumorOnly", sample, sample + "_cnvs.tsv")
    return os.path.join(res, "somatic", "%s-%s" % (sample, pair), "CNAs_%s-%s.txt" % (sample, pair))


def fnum(x, default=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--mode", required=True, choices=["germline", "tumor_normal", "tumor_only"])
    ap.add_argument("--res", required=True)
    ap.add_argument("--out", help="write per-sample table here (tsv)")
    args = ap.parse_args()

    bed = read_bed(os.path.join(args.sim, "bed.bed"))
    folder = os.path.join(args.sim, args.mode)
    samples = read_tsv(os.path.join(folder, "truth_samples.tsv"))
    truth = defaultdict(list)
    for r in read_tsv(os.path.join(folder, "truth_cnvs.tsv")):
        if args.mode == "tumor_normal" and r["origin"] != "somatic":
            continue
        truth[r["sample"]].append(r)

    to_eval = [s for s in samples if (args.mode == "germline") or s["paired_normal"]]
    table = []
    all_clon_err, ev_tot, ev_hit, cn_ok = [], 0, 0, 0
    tp_t = fn_t = fp_t = 0
    per_type = defaultdict(lambda: [0, 0])
    for s in to_eval:
        name = s["sample"]
        path = result_file(args.res, args.mode, name, s["paired_normal"])
        if not os.path.exists(path):
            table.append({"sample": name, "status": "MISSING"})
            continue
        header, calls = read_calls(path)
        n = len(bed[0])
        truth_alt = np.zeros(n, bool)
        call_id = -np.ones(n, int)
        for k, c in enumerate(calls):
            idx = targets_in(bed, c["chr"], int(c["start"]), int(c["end"]))
            call_id[idx] = k
        for t in truth[name]:
            idx = targets_in(bed, t["chr"], int(t["start"]), int(t["end"]))
            truth_alt[idx] = True
            ev_tot += 1
            key = "%s(%s/%s)" % (t["origin"][0], t["major_cn"], t["minor_cn"]) if t["total_cn"] in ("0", "1", "3", "4", "2") else "%s(amp)" % t["origin"][0]
            per_type[key][1] += 1
            covered = call_id[idx] >= 0
            if covered.mean() >= 0.5:
                ev_hit += 1
                per_type[key][0] += 1
                best = np.bincount(call_id[idx][covered]).argmax()
                c = calls[best]
                if args.mode == "tumor_normal":
                    called_cn = fnum(c.get("major_CN_allele")) + fnum(c.get("minor_CN_allele"))
                    true_cn = int(t["total_cn"])
                    ok = called_cn == true_cn or (true_cn >= 8 and called_cn >= 6)
                    clon = fnum(c.get("tumor_clonality"))
                    all_clon_err.append(clon - float(t["cell_fraction"]))
                elif args.mode == "tumor_only":
                    called_cn = fnum(c.get("Major allele")) + fnum(c.get("Minor allele"))
                    true_cn = int(t["total_cn"])
                    ok = called_cn == true_cn or (true_cn >= 8 and called_cn >= 6)
                    if t["origin"] == "somatic":
                        all_clon_err.append(fnum(c.get("Purity")) - float(t["cell_fraction"]))
                else:
                    ok = round(fnum(c.get("CN_change"))) == int(t["total_cn"])
                cn_ok += ok
        called = call_id >= 0
        tp = int((called & truth_alt).sum()); fp = int((called & ~truth_alt).sum()); fn = int((~called & truth_alt).sum())
        tp_t += tp; fp_t += fp; fn_t += fn
        row = {"sample": name, "status": "ok", "n_truth": len(truth[name]), "n_calls": len(calls),
               "sens": round(tp / max(tp + fn, 1), 3), "prec": round(tp / max(tp + fp, 1), 3)}
        if args.mode != "germline":
            row["true_fractions"] = s["cell_fractions"]
            if args.mode == "tumor_normal":
                h = [l for l in header if "clonality by BAF" in l]
                row["called_clonality_header"] = h[0].split(":")[-1].strip() if h else ""
                row["ploidy"] = next((l.split(":")[-1].strip() for l in header if "ploidy" in l), "")
                key = "tumor_clonality"
            else:
                key = "Purity"
            w = defaultdict(int)
            for c in calls:
                w[c.get(key, "")] += len(targets_in(bed, c["chr"], int(c["start"]), int(c["end"])))
            row["called_clonality_by_targets"] = ";".join("%s:%d" % kv for kv in sorted(w.items(), key=lambda kv: -kv[1]))
        table.append(row)

    cols = []
    for r in table:
        for k in r:
            if k not in cols:
                cols.append(k)
    out = open(args.out, "w") if args.out else sys.stdout
    out.write("\t".join(cols) + "\n")
    for r in table:
        out.write("\t".join(str(r.get(k, "")) for k in cols) + "\n")
    if args.out:
        out.close()
    print("== %s: %d samples evaluated, %d missing" % (args.mode, sum(r["status"] == "ok" for r in table),
                                                      sum(r["status"] != "ok" for r in table)))
    print("target sensitivity %.3f, target precision %.3f" % (tp_t / max(tp_t + fn_t, 1), tp_t / max(tp_t + fp_t, 1)))
    print("event recall %d/%d = %.3f; CN correct among detected %.3f" % (ev_hit, ev_tot, ev_hit / max(ev_tot, 1), cn_ok / max(ev_hit, 1)))
    for k in sorted(per_type):
        print("  %-14s detected %d/%d" % (k, per_type[k][0], per_type[k][1]))
    if all_clon_err:
        e = np.array(all_clon_err)
        e = e[~np.isnan(e)]
        if len(e):
            print("clonality error (called - true) over detected somatic events: median %.3f, MAE %.3f, |err|<=0.1: %.2f" % (
                np.median(e), np.mean(np.abs(e)), np.mean(np.abs(e) <= 0.1)))


if __name__ == "__main__":
    main()
