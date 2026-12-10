#!/usr/bin/env python3
"""Report on simulated tetraploid (whole genome doubled) tumors: calls with and without --WGD.

Usage:
  python3 helper_scripts/wgd_report.py --sim wsim --res res_default --res-wgd res_wgd \\
      --tumors TN01_T,TN02_T,TN03_T --control TN05_T --out doc/wgd_example

--sim: simulate_cohorts.py output with --wgd-tumors and --somatic-snvs; --res: ClinCNV tumor-normal
run without --WGD (all pairs); --res-wgd: the WGD tumors run again with --WGD (one run per tumor, same
--out). ClinCNV's own plots (without --noPlot) are copied, downscaled, into the report. Needs numpy,
matplotlib and Pillow.
"""

import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import benchmark_report as br  # noqa: E402
import compare_simulation as cs  # noqa: E402

AUTOSOMES = ["chr%d" % i for i in range(1, 23)]


def header_value(header, key):
    line = next((l for l in header if l.startswith("##" + key)), "")
    return line.split(":", 1)[1].strip() if ":" in line else ""


def calls_in_targets(bed, calls, key, default):
    """Per target value of a call column, default outside calls."""
    out = np.full(len(bed[0]), default, float)
    for c in calls:
        out[cs.targets_in(bed, c["chr"], int(c["start"]), int(c["end"]))] = cs.fnum(c.get(key), default)
    return out


def truth_in_targets(bed, truth, purity):
    """Per target: absolute total and minor CN of the main tumor cells (2/2 outside events), and the
    expected average CN over all cells."""
    n = len(bed[0])
    total = np.full(n, 4.0)
    minor = np.full(n, 2.0)
    avg = np.full(n, (1 - purity) * 2 + purity * 4)
    for t in truth:
        idx = cs.targets_in(bed, t["chr"], int(t["start"]), int(t["end"]))
        f, cn = float(t["cell_fraction"]), int(t["total_cn"])
        total[idx], minor[idx] = cn, int(t["minor_cn"])
        avg[idx] = (1 - purity) * 2 + (purity - f) * 4 + f * cn
    return total, minor, avg


def plot_genome(sim, bed, genome, cov, r_def, r_wgd, path):
    names_n, ncov, names_t, tcov, _ = cov
    chroms, starts, ends = bed
    auto = np.isin(chroms, AUTOSOMES)
    t = tcov[:, names_t.index(r_def["name"])]
    nrm = ncov[:, names_n.index(r_def["pair"])]
    tn = t / np.median(t[auto])
    nn = nrm / np.median(nrm[auto])
    ratio = np.log2((tn + 1e-3) / (nn + 1e-3))
    x = np.array([genome.pos(c, s) for c, s in zip(chroms, starts)])
    p = r_def["purity"]
    total_true, minor_true, avg_true = truth_in_targets(bed, r_def["truth"], p)
    p_wgd = max(r_wgd["inferred"]) if r_wgd["inferred"] else p

    bc, bp, bf = br.read_baf(os.path.join(sim, "tumor_normal", "bafs", r_def["name"] + ".tsv"))
    nbc, nbp, nbf = br.read_baf(os.path.join(sim, "tumor_normal", "bafs", r_def["pair"] + ".tsv"))
    het = (nbf > 0.3) & (nbf < 0.7)
    bx = np.array([genome.pos(c, q) for c, q in zip(bc[het], bp[het])])

    fig, axes = plt.subplots(4, 1, figsize=(15, 9), sharex=True,
                             gridspec_kw={"height_ratios": [3, 2, 2.2, 2.2]})
    ax = axes[0]
    ax.scatter(x[auto], ratio[auto], s=0.4, color="#888", alpha=0.5, rasterized=True)
    # the coverage ratio is relative to the tumor's median, i.e. to the 2/2 level (2 + 2p)
    ax.plot(x[auto], np.log2(avg_true[auto] / (2 + 2 * p)), color="#1f77b4", lw=2.5, label="truth")
    def_y = np.log2(calls_in_targets(bed, r_def["calls"], "CN_change", 2) / 2)
    ax.plot(x[auto], def_y[auto], color="#d62728", lw=1.0, label="ClinCNV without --WGD")
    wgd_y = np.log2(calls_in_targets(bed, r_wgd["calls"], "CN_change", 2 + 2 * p_wgd) / (2 + 2 * p_wgd))
    ax.plot(x[auto], wgd_y[auto], color="#2ca02c", lw=1.0, ls="--", label="ClinCNV --WGD")
    ax.set_ylim(-1.6, 1.6)
    ax.set_ylabel("log2 tumor / normal\n(median = 0)")
    ax.legend(loc="upper right", fontsize=8, ncol=3)

    axes[1].scatter(bx, bf[het], s=0.4, color="#555", alpha=0.5, rasterized=True)
    axes[1].set_ylim(0, 1)
    axes[1].set_ylabel("tumor BAF\n(het in normal)")

    ax = axes[2]
    ax.plot(x, np.minimum(total_true, 8), color="#1f77b4", lw=2.5, label="truth")
    ax.plot(x, np.minimum(calls_in_targets(bed, r_def["calls"], "tumor_CN_change", 2), 8), color="#d62728", lw=1.0,
            label="without --WGD (default 1/1)")
    ax.plot(x, np.minimum(calls_in_targets(bed, r_wgd["calls"], "tumor_CN_change", 4), 8), color="#2ca02c", lw=1.0,
            ls="--", label="--WGD (default 2/2)")
    ax.set_ylim(-0.3, 8.5)
    ax.set_yticks(range(0, 9, 2))
    ax.set_ylabel("tumor copy number\n(capped at 8)")
    ax.legend(loc="upper right", fontsize=8, ncol=3)

    ax = axes[3]
    ax.plot(x, minor_true, color="#1f77b4", lw=2.5, label="truth")
    ax.plot(x, calls_in_targets(bed, r_def["calls"], "minor_CN_allele", 1), color="#d62728", lw=1.0, label="without --WGD")
    ax.plot(x, calls_in_targets(bed, r_wgd["calls"], "minor_CN_allele", 2), color="#2ca02c", lw=1.0, ls="--", label="--WGD")
    ax.set_ylim(-0.3, 3.5)
    ax.set_ylabel("minor allele\ncopy number")

    for a in axes:
        for c in genome.offset:
            a.axvline(genome.offset[c], color="#ccc", lw=0.5)
    axes[3].set_xticks([q for q, _ in genome.ticks])
    axes[3].set_xticklabels([l for _, l in genome.ticks], fontsize=7)
    axes[3].set_xlim(0, genome.total)
    fig.suptitle("%s: tetraploid, purity %.3f, clones %s | without --WGD: clones %s | --WGD: clones %s" % (
        r_def["name"], p, "/".join("%.3f" % f for f in r_def["true_f"]),
        "/".join("%.3g" % f for f in r_def["inferred"]), "/".join("%.3g" % f for f in r_wgd["inferred"])), fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def neutral_snvs(sim, bed, name, calls):
    path = os.path.join(sim, "tumor_normal", "bafs", name + "_somatic.tsv")
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    keep = []
    for r in rows:
        if r[0] not in AUTOSOMES or int(r[5]) < 20:
            continue
        pos = int(r[1])
        if any(c["chr"] == r[0] and int(c["start"]) <= pos <= int(c["end"]) for c in calls):
            continue
        keep.append(float(r[4]))
    return np.array(keep)


def plot_vaf(sim, bed, items, path):
    """items: (r_def, is_wgd) per panel."""
    fig, axes = plt.subplots(1, len(items), figsize=(4.6 * len(items), 3.4), squeeze=False)
    for ax, (r, wgd) in zip(axes[0], items):
        v = neutral_snvs(sim, bed, r["name"], r["calls"])
        ax.hist(v, bins=np.arange(0, 0.8, 0.0125), color="#999")
        P = max(r["inferred"]) if r["inferred"] else np.nan
        ymax = ax.get_ylim()[1]
        ax.axvline(P / 2, color="#d62728", lw=1.5, label="x = P/2 (diploid clonal peak)")
        ax.axvline(P / 4, color="#d62728", lw=1.5, ls="--", label="x/2 (extra peak of the 2/2 model)")
        if wgd:
            p = r["purity"]
            ax.plot([p / (1 + p)], [ymax * 0.95], "v", color="#1f77b4", ms=8, label="truth: before WGD, 2 of 4 copies")
            ax.plot([p / (2 + 2 * p)], [ymax * 0.95], "v", color="#17becf", ms=8, label="truth: after WGD, 1 of 4")
        ax.set_title("%s (%s), P = %.3g, %d SNVs" % (r["name"], "WGD" if wgd else "diploid", P, len(v)), fontsize=9)
        ax.set_xlabel("VAF of somatic SNVs in CN-neutral regions")
        ax.legend(fontsize=6, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def copy_image(src, dst, width):
    from PIL import Image
    im = Image.open(src)
    if im.size[0] > width:
        im = im.resize((width, int(im.size[1] * width / im.size[0])), Image.LANCZOS)
    im.save(dst, optimize=True)


def metrics(r):
    ev = [e for e in r["events"] if e["found"]]
    cn_ok = sum(e["cn_ok"] for e in ev)
    mae = np.nanmean([abs(e["called_f"] - e["f"]) for e in ev]) if ev else np.nan
    return "%d/%d" % (len(ev), len(r["events"])), "%d/%d" % (cn_ok, len(ev)), mae


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim", required=True)
    ap.add_argument("--res", required=True)
    ap.add_argument("--res-wgd", required=True)
    ap.add_argument("--tumors", required=True)
    ap.add_argument("--control", default="")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    tumors = args.tumors.split(",")

    bed, rows_def = br.analyse(args.sim, args.res)
    _, rows_wgd = br.analyse(args.sim, args.res_wgd)
    by_def = {r["name"]: r for r in rows_def}
    by_wgd = {r["name"]: r for r in rows_wgd}
    genome = br.Genome(bed)
    names_n, ncov = br.read_cov(os.path.join(args.sim, "tumor_normal", "normal.cov"))
    names_t, tcov = br.read_cov(os.path.join(args.sim, "tumor_normal", "tumor.cov"))
    cov = (names_n, ncov, names_t, tcov, None)

    L = ["# Whole genome duplication: simulated examples", "",
         "Generated by `helper_scripts/wgd_report.py`. Three simulated tetraploid tumors (whole genome duplication, "
         "no diploid region) called by ClinCNV without and with `--WGD`, compared with the truth. "
         "What the flag does and how the `##WGD evidence` line is computed: "
         "[Whole genome duplication](../somatic_CNA_analysis.md#whole-genome-duplication).", "",
         "## Data", "",
         "```",
         "python3 helper_scripts/simulate_cohorts.py --out wsim --n 8 --seed 3 --cohorts tumor_normal,tumor_only \\",
         "    --wgd-tumors 3 --somatic-snvs 300",
         "Rscript clinCNV.R --normal wsim/tumor_normal/normal.cov --tumor wsim/tumor_normal/tumor.cov \\",
         "    --pair wsim/tumor_normal/pairs.txt --bafFolder wsim/tumor_normal/bafs --bed wsim/bed.bed \\",
         "    --out res_default --hg38 --folderWithScript $PWD",
         "for i in 1 2 3; do",
         "  Rscript clinCNV.R ... --out res_wgd --normalSample TN0${i}_N --tumorSample TN0${i}_T --WGD",
         "done",
         "python3 helper_scripts/wgd_report.py --sim wsim --res res_default --res-wgd res_wgd \\",
         "    --tumors TN01_T,TN02_T,TN03_T --control TN05_T --out doc/wgd_example",
         "```", "",
         "TN01-TN03 are tetraploid: tumor cells are 2/2 outside CNAs. 30% of the long CNAs happened before the doubling "
         "and are clonal (2/0, 4/0, 4/2). The others changed one copy after it (2/1, 3/2, 3/1, 4/2), some of them in a "
         "subclone. There are also homozygous deletions and amplifications. Each tumor has 300 somatic SNVs "
         "(`bafs/<tumor>_somatic.tsv`); half of the clonal ones arose before the doubling. "
         "TN04-TN08 are diploid controls. "
         "Without `--WGD`, the calls of all 8 pairs are identical to the version before the WGD changes.", "",
         "## Summary", "",
         "| tumor | true purity / clones | run | clones in header | ploidy | CNAs found | CN correct | clonality MAE | SNV score |",
         "|---|---|---|---|---|---|---|---|---|"]
    for name in tumors:
        for label, r, res in (("without --WGD", by_def[name], args.res), ("--WGD", by_wgd[name], args.res_wgd)):
            header, _ = cs.read_calls(cs.result_file(res, "tumor_normal", name, r["pair"]))
            ev = header_value(header, "WGD evidence")
            score = ev.split("baseline:")[1].split("(")[0].strip() if "baseline:" in ev else "NA"
            found, cn_ok, mae = metrics(r)
            L.append("| %s | %.3f / %s | %s | %s | %s | %s | %s | %.3f | %s |" % (
                name, r["purity"], ", ".join("%.3f" % f for f in r["true_f"]), label,
                ", ".join("%.3g" % f for f in r["inferred"]), header_value(header, "ploidy"), found, cn_ok, mae, score))
    L += ["",
          "CN correct: among found CNAs, the call covering most of the CNA has the true total copy number. "
          "Clonality MAE: mean |called - true cell fraction| over found CNAs. "
          "Without `--WGD`, ClinCNV describes each tumor as diploid: a main clone at 2p/(1+p) plus a clone at about "
          "half of it. Coverage and BAF fit just as well, but all copy numbers are halved (2/2 becomes 1/1, 4/0 becomes "
          "2/0, 2/1 becomes 1/0 in the half-size clone). With `--WGD`, the main purity is within 0.02 of the truth and "
          "most copy numbers are right. Subclones are less accurate: TN01 (one clone) gets a spurious second clone and "
          "TN02 an extra small one.", ""]

    for name in tumors:
        r_def, r_wgd = by_def[name], by_wgd[name]
        png = "%s_genome.png" % name
        plot_genome(args.sim, bed, genome, cov, r_def, r_wgd, os.path.join(args.out, png))
        header, _ = cs.read_calls(cs.result_file(args.res, "tumor_normal", name, r_def["pair"]))
        header_wgd, _ = cs.read_calls(cs.result_file(args.res_wgd, "tumor_normal", name, r_wgd["pair"]))
        L += ["## %s" % name, "",
              "![%s](%s)" % (name, png), "",
              "From top to bottom: coverage ratio with the expected level (truth) and the levels of both runs; tumor BAF "
              "at the normal's heterozygous SNPs; absolute total copy number of the tumor; minor allele copy number. "
              "Outside calls the default state is drawn (2 copies without `--WGD`, 4 with it). The truth shows somatic "
              "CNAs only: deep drops called by both runs without a truth line are germline deletions of the normal.", "",
              "`##WGD evidence` line without `--WGD`:", "", "```", next(l for l in header if l.startswith("##WGD")), "```", "",
              "with `--WGD`:", "", "```", next(l for l in header_wgd if l.startswith("##WGD")), "```", ""]

    items = [(by_def[n], True) for n in tumors]
    if args.control:
        items.append((by_def[args.control], False))
    plot_vaf(args.sim, bed, items, os.path.join(args.out, "snv_vaf.png"))
    L += ["## Somatic SNVs: what the score sees", "",
          "![SNV VAFs](snv_vaf.png)", "",
          "Somatic SNVs in regions without a call of the run without `--WGD`. P is that run's main clone. In the WGD "
          "tumors, mutations from before the doubling (2 of 4 copies, VAF p/(1+p)) sit exactly at the diploid "
          "clonal peak P/2, because P = 2p/(1+p). Mutations from after the doubling (1 of 4) form a second sharp peak "
          "at half of it. The score is the log-likelihood ratio of a model with this extra peak over a model with "
          "only a 1/v^2 subclonal tail. In the diploid control (%s), the SNVs below the clonal peak are spread out and "
          "the extra peak gets no weight." % (args.control or "-"), ""]

    first = tumors[0]
    pair = by_def[first]["pair"]
    sub = "%s-%s" % (first, pair)
    L += ["## ClinCNV's own plots (%s)" % first, "",
          "These are the PNGs ClinCNV writes into each sample folder (here without `--noPlot`).", ""]
    for label, res, tag in (("without --WGD", args.res, "default"), ("with --WGD", args.res_wgd, "wgd")):
        folder = os.path.join(res, "somatic", sub)
        dst = "%s_%s_CNAs_plot.png" % (first, tag)
        copy_image(os.path.join(folder, sub + "_CNAs_plot.png"), os.path.join(args.out, dst), 1600)
        L += ["**`%s_CNAs_plot.png`, %s**" % (sub, label), "", "![%s](%s)" % (dst, dst), ""]
    L += ["Top panel: tumor BAF at the normal's heterozygous SNPs, with the expected BAFs of the calls. "
          "Middle: coverage as the average copy number over all cells (`CN_change` of the output), with the call "
          "levels; the solid purple line is the baseline, 2 without `--WGD` and 2 (1 + P) with it (3.1 here). "
          "Bottom: minor (lower bar) and major copy number of each call; the solid line is the default state, "
          "2 copies without `--WGD` and 4 with it, blue = gain, red = loss relative to it. "
          "Without `--WGD`, the calls sit in two clones (0.7 and 0.325) with copy numbers 1/0, 2/0 and 2/1. "
          "With `--WGD`, the same segments become single-clone tetraploid states (2/0, 4/0, 3/2, 2/1) at purity "
          "0.55. Coverage and BAF fit equally well, only the reading differs. The chrX calls in the `--WGD` run are "
          "false; male and female chrX are noisier under `--WGD`.", ""]
    L += ["**Clonality barplots** (`<sample>_clonalityBarplot.png`, length of LOH, gains, high gains and losses "
          "per clone; with `--WGD` counted from 4 copies, clones as cell fractions):", ""]
    for label, res, tag in (("without --WGD", args.res, "default"), ("with --WGD", args.res_wgd, "wgd")):
        dst = "%s_%s_clonalityBarplot.png" % (first, tag)
        copy_image(os.path.join(res, "somatic", sub, sub + "_clonalityBarplot.png"), os.path.join(args.out, dst), 1600)
        L += ["%s:" % label, "", "![%s](%s)" % (dst, dst), ""]
    L += ["**Clonality heatmaps** (`<sample>_clonality.png`, likelihood of pairs of purities over all CNAs; "
          "blue = better):", "", "| tumor | without --WGD | --WGD |", "|---|---|---|"]
    for name in tumors:
        s = "%s-%s" % (name, by_def[name]["pair"])
        cells = []
        for res, tag in ((args.res, "default"), (args.res_wgd, "wgd")):
            dst = "%s_%s_clonality.png" % (name, tag)
            copy_image(os.path.join(res, "somatic", s, s + "_clonality.png"), os.path.join(args.out, dst), 320)
            cells.append("![](%s)" % dst)
        L.append("| %s | %s | %s |" % (name, cells[0], cells[1]))
    L += ["", "The purities of the heatmap are model purities. With `--WGD`, a subclone f' is reported as the cell "
          "fraction f = f' (1 + P) / (1 + f'), so the header values differ from the heatmap axis for subclones.", ""]
    with open(os.path.join(args.out, "README.md"), "w") as fh:
        fh.write("\n".join(L))
    print("report written to", args.out)


if __name__ == "__main__":
    main()
