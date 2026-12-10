#!/usr/bin/env python3
"""Benchmark report (markdown + PNG plots) for a simulated tumor-normal cohort.

Usage:
  python3 helper_scripts/benchmark_report.py --sim sim40 --res res40 --out doc/benchmark

--sim is the output folder of simulate_cohorts.py, --res the ClinCNV --out folder
of the tumor-normal run. Needs numpy and matplotlib.

The report contains
  * call accuracy per CNA type (target and event level),
  * purity: true vs. inferred main clone, per sample,
  * clonality: true vs. called cell fraction, per CNA,
  * clone structure: true vs. inferred clones per sample, number of clones,
  * IGV-like whole-genome views (coverage ratio, tumor BAF, truth and calls)
    for the worst samples and one good one.
"""

import argparse
import os
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_simulation as cs  # noqa: E402

CHROMS = ["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY"]
MATCH = 0.05  # a true clone counts as found if an inferred clone is within this distance


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y))
    if ok.sum() < 3 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return float("nan")
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


def read_cov(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    data = np.loadtxt(path, skiprows=1, usecols=range(3, len(header)), dtype=float)
    return header[3:], data


def read_baf(path):
    rows = [l.split("\t") for l in open(path)]
    return (np.array([r[0] for r in rows]), np.array([int(r[1]) for r in rows]),
            np.array([float(r[4]) for r in rows]))


class Genome:
    def __init__(self, bed):
        chroms, starts, ends = bed
        self.offset, x = {}, 0
        self.ticks = []
        for c in CHROMS:
            m = chroms == c
            if not m.any():
                continue
            self.offset[c] = x
            length = ends[m].max()
            self.ticks.append((x + length / 2, c.replace("chr", "")))
            x += length
        self.total = x

    def pos(self, chrom, p):
        return self.offset[chrom] + p


def analyse(sim, res, mode="tumor_normal"):
    """mode tumor_only: res is a --onlyTumor run on the same tumors. Its calls also contain the
    germline CNVs (Purity 1); targets in true germline CNVs are left out of the target counts,
    and the inferred clones are the distinct Purity values below 1."""
    bed = cs.read_bed(os.path.join(sim, "bed.bed"))
    folder = os.path.join(sim, "tumor_normal")
    samples = [s for s in cs.read_tsv(os.path.join(folder, "truth_samples.tsv")) if s["paired_normal"]]
    truth = defaultdict(list)
    germline = defaultdict(list)
    for r in cs.read_tsv(os.path.join(folder, "truth_cnvs.tsv")):
        if r["origin"] == "somatic":
            truth[r["sample"]].append(r)
        else:
            germline[r["sample"]].append(r)
    if mode == "tumor_only":
        k_major, k_minor, k_clon = "Major allele", "Minor allele", "Purity"
    else:
        k_major, k_minor, k_clon = "major_CN_allele", "minor_CN_allele", "tumor_clonality"
    out = []
    for s in samples:
        name, pair = s["sample"], s["paired_normal"]
        path = cs.result_file(res, mode, name, pair)
        if not os.path.exists(path):
            continue
        header, calls = cs.read_calls(path)
        n = len(bed[0])
        call_id = -np.ones(n, int)
        for k, c in enumerate(calls):
            call_id[cs.targets_in(bed, c["chr"], int(c["start"]), int(c["end"]))] = k
        truth_alt = np.zeros(n, bool)
        events = []
        for t in truth[name]:
            idx = cs.targets_in(bed, t["chr"], int(t["start"]), int(t["end"]))
            truth_alt[idx] = True
            cov = call_id[idx] >= 0
            ev = {"type": "amp" if int(t["total_cn"]) >= 8 else "%s/%s" % (t["major_cn"], t["minor_cn"]),
                  "f": float(t["cell_fraction"]), "clone": int(t["clone"]), "n": len(idx),
                  "found": cov.mean() >= 0.5, "called_f": np.nan, "cn_ok": False}
            if ev["found"]:
                c = calls[np.bincount(call_id[idx][cov]).argmax()]
                ev["called_f"] = cs.fnum(c.get(k_clon))
                called_cn = cs.fnum(c.get(k_major)) + cs.fnum(c.get(k_minor))
                true_cn = int(t["total_cn"])
                ev["cn_ok"] = called_cn == true_cn or (true_cn >= 8 and called_cn >= 6)
            events.append(ev)
        called = call_id >= 0
        if mode == "tumor_only":
            keep = np.ones(n, bool)
            for g in germline[name]:
                keep[cs.targets_in(bed, g["chr"], int(g["start"]), int(g["end"]))] = False
            called &= keep
            truth_alt &= keep
            inferred = sorted({cs.fnum(c.get(k_clon)) for c in calls if 0 < cs.fnum(c.get(k_clon)) < 1}, reverse=True)
        else:
            hdr = next((l for l in header if "clonality by BAF" in l), "")
            inferred = sorted({float(x) for x in hdr.split(":")[-1].split(";") if x.strip() and float(x) > 0}, reverse=True)
        true_f = sorted([float(x) for x in s["cell_fractions"].split(";")], reverse=True)
        out.append({
            "name": name, "pair": pair, "sex": s["sex"], "purity": float(s["purity"]),
            "true_f": true_f, "inferred": inferred, "events": events, "calls": calls,
            "tp": int((called & truth_alt).sum()), "fp": int((called & ~truth_alt).sum()),
            "fn": int((~called & truth_alt).sum()), "truth": truth[name],
        })
    for r in out:
        r["sens"] = r["tp"] / max(r["tp"] + r["fn"], 1)
        r["prec"] = r["tp"] / max(r["tp"] + r["fp"], 1)
        r["main_inferred"] = max(r["inferred"]) if r["inferred"] else np.nan
        r["clones_found"] = sum(any(abs(i - t) <= MATCH for i in r["inferred"]) for t in r["true_f"])
        r["clones_spurious"] = sum(not any(abs(i - t) <= MATCH for t in r["true_f"]) for i in r["inferred"])
        # every true clone matched, no unmatched inferred clone, and no extra clone next to a true one
        r["structure_ok"] = (r["clones_found"] == len(r["true_f"]) and r["clones_spurious"] == 0
                             and len(r["inferred"]) == len(r["true_f"]))
    return bed, out


def summary_metrics(rows, cx=None, cy=None):
    """[(metric, formatted value)] for the summary table."""
    ev = [e for r in rows for e in r["events"]]
    found = [e for e in ev if e["found"]]
    tp = sum(r["tp"] for r in rows); fp = sum(r["fp"] for r in rows); fn_ = sum(r["fn"] for r in rows)
    if cx is None:
        cx = [t for r in rows for t in r["true_f"]]
        cy = [min(r["inferred"], key=lambda i: abs(i - t)) if r["inferred"] else np.nan
              for r in rows for t in r["true_f"]]
    pur_x = [r["purity"] for r in rows]; pur_y = [r["main_inferred"] for r in rows]
    pur_err = np.array(pur_y) - np.array(pur_x)
    cl_x = [e["f"] for e in found]; cl_y = [e["called_f"] for e in found]
    cl_err = np.array(cl_y) - np.array(cl_x)
    cl_err = cl_err[~np.isnan(cl_err)]
    sub = [(t, min(r["inferred"], key=lambda i: abs(i - t)) if r["inferred"] else np.nan)
           for r in rows for t in r["true_f"][1:]]
    out = [
        ("target sensitivity / precision", "%.3f / %.3f" % (tp / max(tp + fn_, 1), tp / max(tp + fp, 1))),
        ("CNAs found (>= 50% of targets called)", "%d / %d (%.1f%%)" % (len(found), len(ev), 100 * len(found) / max(len(ev), 1))),
        ("copy number correct among found", "%.1f%%" % (100 * sum(e["cn_ok"] for e in found) / max(len(found), 1))),
        ("purity: Pearson r, MAE, max abs error", "%.3f, %.3f, %.3f" % (pearson(pur_x, pur_y), np.nanmean(np.abs(pur_err)), np.nanmax(np.abs(pur_err)))),
        ("purity within 0.025 / 0.05", "%d / %d of %d" % (np.sum(np.abs(pur_err) <= 0.0251), np.sum(np.abs(pur_err) <= 0.0501), len(rows))),
        ("per-CNA clonality: Pearson r, MAE, median error", "%.3f, %.3f, %+.3f" % (pearson(cl_x, cl_y), np.mean(np.abs(cl_err)), np.median(cl_err))),
        ("per-clone (nearest inferred): Pearson r", "%.3f" % pearson(cx, cy)),
    ]
    if sub:
        out.append(("subclones: Pearson r (n)", "%.3f (%d)" % (pearson([a for a, _ in sub], [b for _, b in sub]), len(sub))))
    out += [
        ("true clones found", "%d / %d" % (sum(r["clones_found"] for r in rows), sum(len(r["true_f"]) for r in rows))),
        ("spurious inferred clones", "%d" % sum(r["clones_spurious"] for r in rows)),
        ("single-clone tumors reported with one clone", "%d / %d" % (
            sum(len(r["true_f"]) == 1 and len(r["inferred"]) == 1 for r in rows), sum(len(r["true_f"]) == 1 for r in rows))),
        ("samples with exactly the right clone structure", "%d / %d" % (sum(r["structure_ok"] for r in rows), len(rows))),
    ]
    return out


def count_by_type(rows):
    by_type = defaultdict(lambda: [0, 0, 0])
    for e in (e for r in rows for e in r["events"]):
        by_type[e["type"]][1] += 1
        by_type[e["type"]][0] += e["found"]
        by_type[e["type"]][2] += e["cn_ok"]
    return by_type


def tumor_only_section(L, rows, to_runs, label, out):
    """Tumor-normal vs. tumor-only calls of the same tumors. to_runs: [(label, rows)]."""
    tn = "tumor-normal"
    runs = [(tn, rows)] + to_runs
    L.append("## Tumor-only vs. tumor-normal (%s, same tumors)\n" % label)
    L.append("The %d tumors called against their matched normal and with `--onlyTumor`, tumor BAFs only. "
             "Tumor-only calls also contain the germline CNVs at Purity 1; targets in true germline CNVs are "
             "left out of the tumor-only target counts, and the inferred clones are the distinct Purity values "
             "below 1 among the calls (tumor-only writes no clone list).\n" % len(rows))
    L.append("| metric | " + " | ".join(l for l, _ in runs) + " |\n" + "|---" * (len(runs) + 1) + "|")
    sums = [dict(summary_metrics(rr)) for _, rr in runs]
    for k, _ in summary_metrics(rows):
        L.append("| %s | " % k + " | ".join(d.get(k, "-") for d in sums) + " |")
    L.append("")
    for i, (lab, rr) in enumerate(to_runs):
        fn = "comparison_tumor_only%s.png" % ("" if i == 0 else "_%d" % (i + 1))
        plot_comparison(rows, rr, tn, lab, os.path.join(out, fn))
        L.append("![%s](%s)\n" % (lab, fn))
    L.append("Every true clone vs. the nearest inferred clonality, %s on the left (as above).\n" % tn)
    counts = [count_by_type(rr) for _, rr in runs]
    L.append("| type (major/minor) | " + " | ".join("found / CN correct (%s)" % l for l, _ in runs) + " |\n"
             + "|---" * (len(runs) + 1) + "|")
    for k in sorted(counts[0]):
        L.append("| %s | " % k + " | ".join("%d / %d, %d" % (c[k][0], c[k][1], c[k][2]) for c in counts) + " |")
    L.append("")
    for lab, rr in runs:
        nc = defaultdict(int)
        for r in rr:
            nc[(len(r["true_f"]), len(r["inferred"]))] += 1
        maxc = max(max(x for x, _ in nc), max(y for _, y in nc))
        L.append("Number of clones, %s (rows: truth, columns: inferred)\n" % lab)
        L.append("| true \\ inferred | " + " | ".join(str(j) for j in range(0, maxc + 1)) + " |")
        L.append("|---" * (maxc + 2) + "|")
        for i in range(1, maxc + 1):
            L.append("| %d | " % i + " | ".join(str(nc.get((i, j), 0)) for j in range(0, maxc + 1)) + " |")
        L.append("")
    by = [{r["name"]: r for r in rr} for _, rr in runs]
    L.append("| sample | true clones | " + " | ".join("clones / sens / prec (%s)" % l for l, _ in runs) + " |\n"
             + "|---" * (len(runs) + 2) + "|")
    for r in sorted(rows, key=lambda r: r["name"]):
        cells = []
        for b in by:
            o = b.get(r["name"])
            cells.append("%s / %.3f / %.3f" % (", ".join("%.3g" % f for f in o["inferred"]) or "none", o["sens"], o["prec"])
                         if o else "-")
        L.append("| %s | %s | " % (r["name"], ", ".join("%.3f" % f for f in r["true_f"])) + " | ".join(cells) + " |")
    L.append("")


def noise_section(L, rows, label, specs, report):
    """Summary tables for runs on the same tumors with/without systematic noise and --denoise:
    one for tumor-normal (starting with the main run) and one for tumor-only runs, if any."""
    runs = {"tumor_normal": [("tumor-normal", rows)], "tumor_only": []}
    for spec in specs:
        path, _, lab = spec.partition("=")
        sim, res, mode = path.split(":")
        runs[mode].append((lab or res, analyse(sim, res, mode)[1]))
    L.append("## Systematic noise and `--denoise` (%s, same tumors)\n" % label)
    L.append("The same tumors with and without simulated systematic noise (`--somatic-noise-factors 3 "
             "--somatic-noise-sd 0.1 --tumor-batch-sd 0.1`: per-target noise profiles with a random weight per "
             "sample plus one profile shared by all tumors, about twice the noise of the log ratios), called "
             "without and with `--denoise 1`. Genome-wide plots and cohorts with arm-level and recurrent CNAs: "
             "[%s](%s).\n" % (report, report))
    for mode, title in (("tumor_normal", "Tumor-normal"), ("tumor_only", "Tumor-only (normal background)")):
        rr_list = runs[mode]
        if len(rr_list) < 2:
            continue
        L.append("### %s\n" % title)
        L.append("| metric | " + " | ".join(l for l, _ in rr_list) + " |\n" + "|---" * (len(rr_list) + 1) + "|")
        sums = [dict(summary_metrics(rr)) for _, rr in rr_list]
        for k, _ in summary_metrics(rows):
            L.append("| %s | " % k + " | ".join(d.get(k, "-") for d in sums) + " |")
        L.append("")


def plot_comparison(base_rows, rows, base_label, label, path):
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), sharey=True)
    for ax, rr, lab in ((axes[0], base_rows, base_label), (axes[1], rows, label)):
        x = [t for r in rr for t in r["true_f"]]
        y = [min(r["inferred"], key=lambda i: abs(i - t)) if r["inferred"] else 0 for r in rr for t in r["true_f"]]
        ok = sum(r["structure_ok"] for r in rr)
        ax.plot([0, 1], [0, 1], color="#999", lw=1, ls="--")
        ax.fill_between([0, 1], [-MATCH, 1 - MATCH], [MATCH, 1 + MATCH], color="#ddd", alpha=0.5)
        ax.scatter(x, y, s=20, c=[1 + k for r in rr for k in range(len(r["true_f"]))], cmap="viridis",
                   vmin=1, vmax=3, edgecolor="k", lw=0.3)
        # inferred clones that are not the nearest one of any true clone: extra or spurious
        ex, ey = [], []
        for r in rr:
            used = {min(r["inferred"], key=lambda i: abs(i - t)) for t in r["true_f"]} if r["inferred"] else set()
            for i in r["inferred"]:
                if i not in used:
                    ex.append(min(r["true_f"], key=lambda t: abs(i - t))); ey.append(i)
        ax.scatter(ex, ey, s=30, marker="x", color="#d62728", label="extra inferred clone (n=%d)" % len(ex))
        ax.legend(fontsize=7, loc="upper left")
        ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.02)
        ax.set_xlabel("true clone cell fraction")
        ax.set_title("%s: right structure %d/%d" % (lab, ok, len(rr)), fontsize=10)
    axes[0].set_ylabel("nearest inferred clonality")
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


# ------------------------------------------------------------- plots ----

def plot_purity(rows, path):
    x = [r["purity"] for r in rows]
    y = [r["main_inferred"] for r in rows]
    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    ax.plot([0, 1], [0, 1], color="#999", lw=1, ls="--")
    ax.scatter(x, y, s=28, c=[len(r["true_f"]) for r in rows], cmap="viridis", vmin=1, vmax=3,
               edgecolor="k", lw=0.4)
    ax.set_xlim(0.3, 1.02); ax.set_ylim(0.3, 1.02)
    ax.set_xlabel("true purity (main clone)"); ax.set_ylabel("inferred main clonality")
    ax.set_title("Purity  r = %.3f" % pearson(x, y), fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


def plot_event_clonality(rows, path):
    fig, ax = plt.subplots(figsize=(4.8, 4.5))
    ax.plot([0, 1], [0, 1], color="#999", lw=1, ls="--")
    colors = {0: "#1f77b4", 1: "#ff7f0e", 2: "#2ca02c"}
    xs, ys = [], []
    for clone in (0, 1, 2):
        x = [e["f"] for r in rows for e in r["events"] if e["found"] and e["clone"] == clone]
        y = [e["called_f"] for r in rows for e in r["events"] if e["found"] and e["clone"] == clone]
        if x:
            ax.scatter(x, y, s=10, alpha=0.6, color=colors[clone], label="clone %d (n=%d)" % (clone + 1, len(x)))
        xs += x; ys += y
    ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.02)
    ax.set_xlabel("true cell fraction of CNA"); ax.set_ylabel("called tumor_clonality")
    ax.set_title("Per-CNA clonality  r = %.3f" % pearson(xs, ys), fontsize=10)
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


def plot_clone_matching(rows, path):
    x, y = [], []
    for r in rows:
        for t in r["true_f"]:
            near = min(r["inferred"], key=lambda i: abs(i - t)) if r["inferred"] else np.nan
            x.append(t); y.append(near)
    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    ax.plot([0, 1], [0, 1], color="#999", lw=1, ls="--")
    ax.fill_between([0, 1], [-MATCH, 1 - MATCH], [MATCH, 1 + MATCH], color="#ddd", alpha=0.5)
    ax.scatter(x, y, s=20, edgecolor="k", lw=0.3)
    ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.02)
    ax.set_xlabel("true clone cell fraction"); ax.set_ylabel("nearest inferred clonality")
    ax.set_title("Every true clone  r = %.3f" % pearson(x, y), fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)
    return x, y


def plot_structure(rows, path):
    rows = sorted(rows, key=lambda r: r["purity"])
    fig, ax = plt.subplots(figsize=(11, 3.6))
    for i, r in enumerate(rows):
        ax.scatter([i] * len(r["true_f"]), r["true_f"], s=60, facecolor="none", edgecolor="k", lw=1)
        ax.scatter([i] * len(r["inferred"]), r["inferred"], s=22, marker="x",
                   color="#2ca02c" if r["structure_ok"] else "#d62728")
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels([r["name"].replace("_T", "") for r in rows], rotation=90, fontsize=7)
    ax.set_ylabel("cell fraction"); ax.set_ylim(0, 1.05)
    ax.set_title("Clones per sample (circles: truth, crosses: inferred; red = structure differs)", fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


def plot_igv(sim, bed, genome, r, cov, path):
    names_n, ncov, names_t, tcov, norm_median = cov
    chroms, starts, ends = bed
    t = tcov[:, names_t.index(r["name"])]
    nrm = ncov[:, names_n.index(r["pair"])]
    # coverage ratio: tumor vs. its normal, both scaled to their autosomal medians,
    # then divided by the cohort's per-target median to remove target efficiency
    auto = ~np.isin(chroms, ["chrX", "chrY"])
    tn = t / np.median(t[auto]); nn = nrm / np.median(nrm[auto])
    ratio = np.log2((tn + 1e-3) / (nn + 1e-3))
    x = np.array([genome.pos(c, s) for c, s in zip(chroms, starts)])
    bc, bp, bf = read_baf(os.path.join(sim, "tumor_normal", "bafs", r["name"] + ".tsv"))
    nbc, nbp, nbf = read_baf(os.path.join(sim, "tumor_normal", "bafs", r["pair"] + ".tsv"))
    het = (nbf > 0.3) & (nbf < 0.7)
    bx = np.array([genome.pos(c, p) for c, p in zip(bc[het], bp[het])])

    # the clonality colour bar gets its own row at the bottom, so all genome panels keep the same x range
    fig = plt.figure(figsize=(14, 7.0))
    gs = fig.add_gridspec(5, 1, height_ratios=[3, 2, 0.6, 0.6, 0.25], hspace=0.12,
                          left=0.07, right=0.98, top=0.93, bottom=0.12)
    axes = [fig.add_subplot(gs[0])]
    axes += [fig.add_subplot(gs[i], sharex=axes[0]) for i in range(1, 4)]
    cax = fig.add_subplot(gs[4])
    ax = axes[0]
    ax.scatter(x[auto], ratio[auto], s=0.4, color="#777", alpha=0.5, rasterized=True)
    for tr in r["truth"]:
        f, cn = float(tr["cell_fraction"]), int(tr["total_cn"])
        y = np.log2(max((1 - f) * 2 + f * cn, 0.05) / 2)
        ax.plot([genome.pos(tr["chr"], int(tr["start"])), genome.pos(tr["chr"], int(tr["end"]))], [y, y],
                color="#1f77b4", lw=3, solid_capstyle="butt")
    for c in r["calls"]:
        y = np.log2(max(cs.fnum(c.get("CN_change"), 2), 0.05) / 2)
        ax.plot([genome.pos(c["chr"], int(c["start"])), genome.pos(c["chr"], int(c["end"]))], [y, y],
                color="#d62728", lw=1.2)
    ax.set_ylim(-2.2, 2.2); ax.set_ylabel("log2 T/N")
    ax.plot([], [], color="#1f77b4", lw=3, label="truth"); ax.plot([], [], color="#d62728", lw=1.2, label="ClinCNV")
    ax.legend(loc="upper right", fontsize=7, ncol=2)
    axes[1].scatter(bx, bf[het], s=0.4, color="#555", alpha=0.5, rasterized=True)
    axes[1].set_ylim(0, 1); axes[1].set_ylabel("tumor BAF\n(het in N)")
    cmap = plt.get_cmap("plasma")
    for tr in r["truth"]:
        axes[2].axvspan(genome.pos(tr["chr"], int(tr["start"])), genome.pos(tr["chr"], int(tr["end"])),
                        color=cmap(float(tr["cell_fraction"])), lw=0)
    for c in r["calls"]:
        axes[3].axvspan(genome.pos(c["chr"], int(c["start"])), genome.pos(c["chr"], int(c["end"])),
                        color=cmap(cs.fnum(c.get("tumor_clonality"), 0)), lw=0)
    axes[2].set_ylabel("truth", rotation=0, ha="right", va="center", fontsize=8)
    axes[3].set_ylabel("calls", rotation=0, ha="right", va="center", fontsize=8)
    for a in axes[2:]:
        a.set_yticks([])
    for a in axes:
        for c in genome.offset:
            a.axvline(genome.offset[c], color="#ccc", lw=0.5)
    axes[3].set_xticks([p for p, _ in genome.ticks])
    axes[3].set_xticklabels([l for _, l in genome.ticks], fontsize=7)
    axes[3].set_xlim(0, genome.total)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 1))
    for a in axes[:3]:
        a.tick_params(labelbottom=False)
    cax.set_position([cax.get_position().x0 + 0.3 * cax.get_position().width, cax.get_position().y0 - 0.03,
                      0.4 * cax.get_position().width, cax.get_position().height])
    fig.colorbar(sm, cax=cax, orientation="horizontal", label="clonality (truth and calls)")
    fig.suptitle("%s (%s)  true clones %s  inferred %s  sens %.2f prec %.2f" % (
        r["name"], r["sex"], "/".join("%.2f" % f for f in r["true_f"]),
        "/".join("%.3g" % f for f in r["inferred"]), r["sens"], r["prec"]), fontsize=10)
    fig.savefig(path, dpi=100); plt.close(fig)


# ------------------------------------------------------------- main -----

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--res", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="ClinCNV tumor-normal benchmark on simulated data")
    ap.add_argument("--n-igv", type=int, default=6, help="number of worst samples to show")
    ap.add_argument("--notes", help="markdown file inserted after the summary (e.g. hand-written findings)")
    ap.add_argument("--baseline", help="ClinCNV --out folder of another version on the same data, for a comparison table")
    ap.add_argument("--baseline-label", default="baseline")
    ap.add_argument("--label", default="this version")
    ap.add_argument("--tumor-only", action="append", default=[], metavar="RES[=LABEL]",
                    help="ClinCNV --out folder of a --onlyTumor run on the same tumors, for a tumor-only vs. "
                    "tumor-normal section; can be given several times")
    ap.add_argument("--noise-run", action="append", default=[], metavar="SIM:RES:MODE=LABEL",
                    help="a run for the systematic noise / --denoise section: simulation folder (the same tumors, "
                    "possibly with --somatic-noise-*), ClinCNV --out folder, tumor_normal or tumor_only; repeatable")
    ap.add_argument("--noise-report", default="systematic_noise_removal_performance.md",
                    help="report linked from the --denoise section")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    bed, rows = analyse(args.sim, args.res)
    base_rows = analyse(args.sim, args.baseline)[1] if args.baseline else None
    to_runs = []
    for spec in args.tumor_only:
        res, _, lab = spec.partition("=")
        to_runs.append((lab or "tumor-only", analyse(args.sim, res, "tumor_only")[1]))
    genome = Genome(bed)

    plot_purity(rows, os.path.join(args.out, "purity.png"))
    plot_event_clonality(rows, os.path.join(args.out, "clonality_per_cna.png"))
    cx, cy = plot_clone_matching(rows, os.path.join(args.out, "clonality_per_clone.png"))
    plot_structure(rows, os.path.join(args.out, "clone_structure.png"))

    folder = os.path.join(args.sim, "tumor_normal")
    names_n, ncov = read_cov(os.path.join(folder, "normal.cov"))
    names_t, tcov = read_cov(os.path.join(folder, "tumor.cov"))
    cov = (names_n, ncov, names_t, tcov, None)

    # worst samples: by precision, sensitivity and clone structure; plus the best one
    def badness(r):
        return (1 - r["prec"]) + (1 - r["sens"]) + 0.5 * (not r["structure_ok"])
    ranked = sorted(rows, key=badness, reverse=True)
    show = ranked[:args.n_igv] + [ranked[-1]]
    igv = []
    for r in show:
        fn = "igv_%s.png" % r["name"]
        plot_igv(args.sim, bed, genome, r, cov, os.path.join(args.out, fn))
        igv.append((r, fn))

    # ---- numbers
    ev = [e for r in rows for e in r["events"]]
    by_type = count_by_type(rows)
    base_by_type = count_by_type(base_rows) if base_rows is not None else None
    by_clone = defaultdict(lambda: [0, 0])
    for e in ev:
        by_clone[e["clone"]][1] += 1
        by_clone[e["clone"]][0] += e["found"]

    L = []
    L.append("# %s\n" % args.title)
    L.append("Generated by `helper_scripts/benchmark_report.py` from `%s` (truth) and `%s` (ClinCNV output).\n"
             % (os.path.basename(os.path.normpath(args.sim)), os.path.basename(os.path.normpath(args.res))))
    L.append("%d tumor-normal pairs, %d targets, %d somatic CNAs. A true clone counts as found when an inferred "
             "clonality is within %.2f of it; the clone structure is right when every true clone is found and "
             "the number of inferred clones equals the true one.\n" % (len(rows), len(bed[0]), len(ev), MATCH))
    summary = summary_metrics(rows, cx, cy)
    if base_rows is not None:
        common = {r["name"] for r in rows} & {r["name"] for r in base_rows}
        bsum = summary_metrics(base_rows)
        L.append("## %s vs. %s\n" % (args.baseline_label, args.label))
        if len(common) < len(rows) or len(base_rows) < len(rows):
            L.append("%s produced results for %d of %d pairs.\n" % (args.baseline_label, len(base_rows), len(rows)))
        L.append("| metric | %s | %s |\n|---|---|---|" % (args.baseline_label, args.label))
        bd = dict(bsum)
        for k, v in summary:
            L.append("| %s | %s | %s |" % (k, bd.get(k, "-"), v))
        L.append("")
        plot_comparison(base_rows, rows, args.baseline_label, args.label, os.path.join(args.out, "comparison.png"))
        L.append("![comparison](comparison.png)\n")
        L.append("Every true clone vs. the nearest inferred clonality (grey band = +-%.2f; colour = clone 1/2/3), "
                 "left: %s, right: %s. Red crosses: inferred clones that are nobody's nearest, plotted at the "
                 "closest true clone.\n" % (MATCH, args.baseline_label, args.label))
    else:
        L.append("## Summary\n")
        L.append("| metric | value |\n|---|---|")
        for k, v in summary:
            L.append("| %s | %s |" % (k, v))
        L.append("")

    if to_runs:
        tumor_only_section(L, rows, to_runs, args.label, args.out)

    if args.noise_run:
        noise_section(L, rows, args.label, args.noise_run, args.noise_report)

    if args.notes:
        L.append(open(args.notes).read().rstrip() + "\n")
    if to_runs or args.noise_run or args.notes:
        L.append("## Details (%s)\n" % args.label)
    L.append("### CNAs by type\n")
    if base_by_type is None:
        L.append("| type (major/minor) | found | CN correct among found |\n|---|---|---|")
    else:
        L.append("| type (major/minor) | found | CN correct among found | found (%s) | CN correct (%s) |\n"
                 "|---|---|---|---|---|" % (args.baseline_label, args.baseline_label))
    for k in sorted(by_type):
        f, n, ok = by_type[k]
        line = "| %s | %d / %d | %d |" % (k, f, n, ok)
        if base_by_type is not None:
            bf, bn, bok = base_by_type[k]
            line += " %d / %d | %d |" % (bf, bn, bok)
        L.append(line)
    L.append("\n### CNAs by clone (1 = main)\n")
    L.append("| clone | found |\n|---|---|")
    for k in sorted(by_clone):
        L.append("| %d | %d / %d |" % (k + 1, by_clone[k][0], by_clone[k][1]))
    def clone_table(rr, title):
        nc = defaultdict(int)
        for r in rr:
            nc[(len(r["true_f"]), len(r["inferred"]))] += 1
        maxc = max(max(a for a, _ in nc), max(b for _, b in nc))
        L.append("\n### %s\n" % title)
        L.append("| true \\ inferred | " + " | ".join(str(j) for j in range(0, maxc + 1)) + " |")
        L.append("|---" * (maxc + 2) + "|")
        for i in range(1, maxc + 1):
            L.append("| %d | " % i + " | ".join(str(nc.get((i, j), 0)) for j in range(0, maxc + 1)) + " |")
    clone_table(rows, "Number of clones (rows: truth, columns: inferred)")
    if base_rows is not None:
        clone_table(base_rows, "Number of clones, %s (rows: truth, columns: inferred)" % args.baseline_label)

    L.append("\n## Purity\n")
    L.append("![purity](purity.png)\n")
    L.append("Colour = number of true clones. Purity here is the largest clonality ClinCNV reports.\n")
    L.append("## Clonality\n")
    L.append("![per CNA](clonality_per_cna.png) ![per clone](clonality_per_clone.png)\n")
    L.append("Left: every found CNA, true cell fraction vs. `tumor_clonality` of the call covering most of it. "
             "Right: every true clone vs. the nearest inferred clonality (grey band = +-%.2f).\n" % MATCH)
    L.append("![structure](clone_structure.png)\n")

    L.append("## Per sample\n")
    base_by_name = {r["name"]: r for r in base_rows} if base_rows is not None else None
    hdr = "| sample | sex | true clones | inferred clones | CNAs found | sens | prec | structure |"
    if base_by_name is not None:
        hdr += " inferred (%s) | structure (%s) |" % (args.baseline_label, args.baseline_label)
    L.append(hdr + "\n" + "|---" * hdr.count(" | ") + "|---|")
    for r in sorted(rows, key=lambda r: r["name"]):
        line = "| %s | %s | %s | %s | %d/%d | %.3f | %.3f | %s |" % (
            r["name"], r["sex"], ", ".join("%.3f" % f for f in r["true_f"]),
            ", ".join("%.3g" % f for f in r["inferred"]),
            sum(e["found"] for e in r["events"]), len(r["events"]), r["sens"], r["prec"],
            "ok" if r["structure_ok"] else "differs")
        if base_by_name is not None:
            b = base_by_name.get(r["name"])
            line += (" %s | %s |" % (", ".join("%.3g" % f for f in b["inferred"]) or "none",
                                     "ok" if b["structure_ok"] else "differs")) if b else " - | - |"
        L.append(line)

    L.append("\n## Whole-sample views\n")
    L.append("IGV-like genome-wide views. Top: log2 tumor/normal coverage ratio per target (grey), truth "
             "(blue, expected log2 of the purity/clonality-adjusted copy number) and ClinCNV calls (red). "
             "Second: tumor BAF at SNVs that are heterozygous in the normal. Bottom two bars: truth and calls, "
             "coloured by clonality. Shown: the %d worst samples (precision, sensitivity, clone structure) and "
             "the best one.\n" % args.n_igv)
    for r, fn in igv:
        L.append("### %s\n" % r["name"])
        L.append("True clones %s, inferred %s; sensitivity %.3f, precision %.3f.\n" % (
            ", ".join("%.3f" % f for f in r["true_f"]), ", ".join("%.3g" % f for f in r["inferred"]) or "none",
            r["sens"], r["prec"]))
        L.append("![%s](%s)\n" % (r["name"], fn))
    with open(os.path.join(args.out, "README.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L[:20]))


if __name__ == "__main__":
    main()
