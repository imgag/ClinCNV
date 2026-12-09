#!/usr/bin/env python3
"""Deliberately rough synthetic cohorts for technical testing of ClinCNV.

This is NOT a biological simulator. It produces inputs in the formats ClinCNV
reads, with a known truth, so the germline, somatic (tumor-normal) and
tumor-only code paths can be exercised and their output compared to the truth.

Model (kept as simple as possible):
  * bed: equally spaced 120bp targets over every chromosome in the cytobands
    file (centromere bands skipped), random GC in [0.35, 0.65].
  * coverage: Poisson(sample_depth * target_efficiency * copy_number / 2).
    target_efficiency is a per-target factor shared by all samples (mimics
    capture efficiency so that the cohort median actually matters).
  * germline: random sex, a few short germline CNVs per sample.
  * somatic: one tumor per normal. Purity in [0.4, 0.95], 1 to --max-clones clones.
    Tens of long (multi-Mb) allele-specific CNAs, plus 2 homozygous
    deletions and 2 high-copy amplifications of ~10-15 targets, all clonal.
    A CNA in a cell fraction f changes the expected copy number to
    (1 - f) * 2 + f * (major + minor).
  * BAF: SNVs at a random subset of targets (one SNV per target, middle of
    the target). Genotypes in the normal are het (60%) or hom-alt (40%).
    Read depth ~ Poisson, alt reads ~ Binomial(depth, expected alt fraction),
    where the expected alt fraction follows the purity/clonality-adjusted
    allele copy numbers. The alt allele sits on the major or the minor
    haplotype with probability 1/2. --het-balance scales het alt fractions
    (0.5 = no reference bias; real data is closer to 0.48).

Outputs (under --out):
  bed.bed
  germline/normal.cov, germline/truth_samples.tsv, germline/truth_cnvs.tsv
  tumor_normal/{normal.cov,tumor.cov,pairs.txt,bafs/*.tsv,truth_*.tsv}
  tumor_only/{normal.cov,bafs/*.tsv,truth_*.tsv}
    (tumor_only/normal.cov holds background normals and the tumors together,
     as ClinCNV's --onlyTumor mode expects)
  off-targets (tumor-normal and tumor-only only; --offtarget-bin 0 disables):
  offtarget.bed, tumor_normal/{normal,tumor}_offtarget.cov,
  tumor_only/normal_offtarget.cov

Off-targets: the genome (centromere bands skipped) is tiled into
--offtarget-bin bp bins. Reads per bin ~ Poisson(lambda * eff * g * CN / 2),
lambda = depth * bin / read length, eff ~ Gamma(5, 1/5) per bin (shared by all
samples), g ~ Gamma(10, 1/10) per bin and sample (extra noise). The written
value is the mean depth (reads * read length / bin), mean --offtarget-depth
(default 0.05x). The copy number of a bin is the one of the nearest target.
Off-target data come from a separate random stream, so on-target data and
BAFs are identical with and without off-targets.

Usage:
  python3 helper_scripts/simulate_cohorts.py --out sim --n 25 --seed 1
"""

import argparse
import os

import numpy as np

TARGET_LEN = 120
AUTOSOMES = ["chr%d" % i for i in range(1, 23)]


# ---------------------------------------------------------------- bed ----

def read_cytobands(path):
    """Return {chrom: (chrom_length, cen_start, cen_end)}."""
    rows = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 5:
                continue
            rows.setdefault(f[0], []).append((int(f[1]), int(f[2]), int(f[4])))
    out = {}
    for chrom, bands in rows.items():
        out[chrom] = (bands[0][2], min(b[0] for b in bands), max(b[1] for b in bands))
    return out


def make_bed(cyto, n_targets, rng):
    total = sum(v[0] for v in cyto.values())
    spacing = total // n_targets
    chroms, starts = [], []
    order = sorted(cyto, key=lambda c: (len(c), c))
    for chrom in order:
        length, cs, ce = cyto[chrom]
        pos = np.arange(spacing // 2, length - TARGET_LEN, spacing)
        pos = pos[(pos + TARGET_LEN < cs) | (pos > ce)]
        chroms += [chrom] * len(pos)
        starts.append(pos)
    starts = np.concatenate(starts)
    chroms = np.array(chroms)
    gc = np.round(rng.uniform(0.35, 0.65, len(starts)), 2)
    return chroms, starts, starts + TARGET_LEN, gc, spacing


def make_offtarget_bed(cyto, bin_len, rng):
    """Tile every chromosome (centromere bands skipped) into bin_len bins."""
    chroms, starts = [], []
    for chrom in sorted(cyto, key=lambda c: (len(c), c)):
        length, cs, ce = cyto[chrom]
        pos = np.arange(0, length - bin_len + 1, bin_len)
        pos = pos[(pos + bin_len <= cs) | (pos >= ce)]
        chroms += [chrom] * len(pos)
        starts.append(pos)
    starts = np.concatenate(starts)
    chroms = np.array(chroms)
    gc = np.round(rng.uniform(0.35, 0.55, len(starts)), 2)
    return chroms, starts, starts + bin_len, gc


def nearest_target(off_chroms, off_mid, chroms, starts, chrom_idx):
    """Index of the on-target closest to each off-target bin (same chromosome)."""
    out = np.zeros(len(off_chroms), int)
    for chrom in np.unique(off_chroms):
        sel = np.where(off_chroms == chrom)[0]
        idx = chrom_idx[chrom]
        st = starts[idx]
        j = np.clip(np.searchsorted(st, off_mid[sel]), 1, len(st) - 1)
        left_closer = (off_mid[sel] - st[j - 1]) < (st[j] - off_mid[sel])
        out[sel] = idx[np.where(left_closer, j - 1, j)]
    return out


def simulate_offtarget(sample, depth, eff, nearest, bin_len, read_len, rng):
    lam = depth * bin_len / read_len
    noise = rng.gamma(10, 1 / 10.0, len(eff))
    reads = rng.poisson(lam * eff * noise * sample.total()[nearest] / 2.0)
    return np.round(reads * read_len / bin_len, 4)


# ---------------------------------------------------------- utilities ----

ARM = None  # per-target arm id, set in main(); segments never cross a centromere


def pick_segment(free, chrom_idx, chroms_allowed, length, rng, tries=200):
    """Pick [i, i+length) on one chromosome arm where every target is free."""
    for _ in range(tries):
        chrom = chroms_allowed[rng.integers(len(chroms_allowed))]
        idx = chrom_idx[chrom]
        if len(idx) <= length + 2:
            continue
        s = rng.integers(0, len(idx) - length)
        seg = idx[s:s + length]
        if free[seg].all() and ARM[seg[0]] == ARM[seg[-1]]:
            free[seg] = False
            return seg
    return None


class Sample:
    """Per-target allele copy numbers (cell-fraction weighted) of one sample."""

    def __init__(self, name, sex, n):
        self.name = name
        self.sex = sex
        self.hapA = np.ones(n)  # expected copies of haplotype A
        self.hapB = np.ones(n)
        self.events = []

    def total(self):
        return self.hapA + self.hapB


def new_germline(name, chroms, chrom_idx, rng, n_cnvs_mean=3):
    n = len(chroms)
    s = Sample(name, rng.choice(["M", "F"]), n)
    if s.sex == "M":
        for c in ("chrX", "chrY"):
            s.hapB[chrom_idx.get(c, [])] = 0
    else:
        s.hapA[chrom_idx.get("chrY", [])] = 0
        s.hapB[chrom_idx.get("chrY", [])] = 0
    free = np.ones(n, bool)
    for c in ("chrX", "chrY"):
        free[chrom_idx.get(c, [])] = False
    for _ in range(rng.poisson(n_cnvs_mean)):
        major, minor = [(1, 0), (1, 0), (2, 1), (0, 0)][rng.integers(4)]
        seg = pick_segment(free, chrom_idx, AUTOSOMES, int(rng.integers(4, 30)), rng)
        if seg is None:
            continue
        s.hapA[seg], s.hapB[seg] = major, minor
        s.events.append(("germline", seg, major, minor, 1.0, 0))
    s.free = free
    return s


def add_somatic(normal, name, chroms, chrom_idx, rng, args):
    """Copy a normal and put somatic CNAs on top. Returns tumor + its clone info."""
    t = Sample(name, normal.sex, len(chroms))
    t.hapA, t.hapB = normal.hapA.copy(), normal.hapB.copy()
    t.events = list(normal.events)  # germline CNVs are inherited
    free = normal.free.copy()
    for ev in normal.events:  # keep somatic events away from germline CNVs
        free[ev[1]] = False
    purity = round(float(rng.uniform(args.min_purity, args.max_purity)), 3)
    n_clones = int(rng.integers(1, args.max_clones + 1))
    fractions = [purity]
    if n_clones == 2:
        fractions.append(round(purity * float(rng.uniform(0.35, 0.65)), 3))
    elif n_clones == 3:
        f2 = purity * float(rng.uniform(0.55, 0.75))
        f3 = max(purity * float(rng.uniform(0.25, 0.4)), args.min_clone)
        fractions.append(round(f2, 3))
        if f2 - f3 >= 0.1:
            fractions.append(round(f3, 3))
        n_clones = len(fractions)
    spacing = args.spacing
    plan = []
    for _ in range(int(rng.integers(args.min_long, args.max_long + 1))):
        mb = rng.uniform(2, 20)
        length = max(int(mb * 1e6 / spacing), 15)
        major, minor = [(1, 0), (1, 0), (2, 1), (2, 1), (2, 0), (3, 1), (2, 2)][rng.integers(7)]
        if n_clones == 2:
            clone = 1 if rng.random() < 0.4 else 0
        elif n_clones == 3:
            r = rng.random()
            clone = 0 if r < 0.5 else (1 if r < 0.75 else 2)
        else:
            clone = 0
        plan.append((length, major, minor, clone))
    for _ in range(2):  # homozygous deletions, clonal
        plan.append((int(rng.integers(10, 16)), 0, 0, 0))
    for _ in range(2):  # high-copy amplifications, clonal
        cn = int(rng.integers(8, 13))
        plan.append((int(rng.integers(10, 16)), cn - 1, 1, 0))
    for length, major, minor, clone in plan:
        seg = pick_segment(free, chrom_idx, AUTOSOMES, length, rng)
        if seg is None:
            continue
        f = fractions[clone]
        # normal is diploid 1/1 in these targets (germline CNVs were excluded)
        t.hapA[seg] = (1 - f) * 1 + f * major
        t.hapB[seg] = (1 - f) * 1 + f * minor
        t.events.append(("somatic", seg, major, minor, f, clone))
    return t, purity, n_clones, fractions


# ------------------------------------------------------------- output ----

def write_cov(path, chroms, starts, ends, samples, coverages):
    with open(path, "w") as fh:
        fh.write("chr\tstart\tend\t" + "\t".join(s.name for s in samples) + "\n")
        mat = np.column_stack(coverages)
        for i in range(len(chroms)):
            fh.write("%s\t%d\t%d\t%s\n" % (chroms[i], starts[i], ends[i],
                                           "\t".join(map(str, mat[i]))))


def simulate_coverage(sample, depth, efficiency, rng):
    return rng.poisson(depth * efficiency * sample.total() / 2.0)


def make_snvs(n, rng, rate):
    """Positions (target indices) and genotype per sample: True = het."""
    idx = np.sort(rng.choice(n, int(n * rate), replace=False))
    het = rng.random(len(idx)) < 0.6
    alt_on_A = rng.random(len(idx)) < 0.5
    return idx, het, alt_on_A


def write_baf(path, sample, germline, snvs, chroms, starts, depth, rng, het_balance=0.5):
    """germline: the normal of this individual. An SNV whose alt haplotype has no
    germline copy (male chrX/chrY, germline deletions) is not in a real BAF file."""
    idx, het, alt_on_A = snvs
    a, b = sample.hapA[idx], sample.hapB[idx]
    tot = a + b
    germ_alt = np.where(het, np.where(alt_on_A, germline.hapA[idx], germline.hapB[idx]),
                        germline.hapA[idx] + germline.hapB[idx])
    keep = (tot > 0) & (germ_alt > 0)
    alt_frac = np.where(het, 2 * het_balance * np.where(alt_on_A, a, b) / np.where(keep, tot, 1), 1.0)
    alt_frac = np.clip(alt_frac, 0.0, 1.0)
    dp = rng.poisson(depth * tot / 2.0)
    alt = rng.binomial(dp, alt_frac)
    with open(path, "w") as fh:
        for k in np.where(keep & (dp > 0))[0]:
            i = idx[k]
            pos = starts[i] + TARGET_LEN // 2
            fh.write("%s\t%d\t%d\t%s_%d\t%.4f\t%d\n" % (
                chroms[i], pos, pos, chroms[i], pos, alt[k] / dp[k], dp[k]))


def write_truth(folder, chroms, starts, ends, rows, samples_rows):
    with open(os.path.join(folder, "truth_samples.tsv"), "w") as fh:
        fh.write("sample\tsex\tpurity\tn_clones\tcell_fractions\tpaired_normal\n")
        for r in samples_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(folder, "truth_cnvs.tsv"), "w") as fh:
        fh.write("sample\tchr\tstart\tend\tn_targets\torigin\tmajor_cn\tminor_cn\t"
                 "total_cn\tcell_fraction\tclone\n")
        for name, (origin, seg, major, minor, f, clone) in rows:
            fh.write("%s\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%.3f\t%d\n" % (
                name, chroms[seg[0]], starts[seg[0]], ends[seg[-1]], len(seg),
                origin, major, minor, major + minor, f, clone))


# --------------------------------------------------------------- main ----

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cytobands", default=os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "cytobandsHG38.txt"))
    ap.add_argument("--n", type=int, default=25, help="samples per cohort")
    ap.add_argument("--targets", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min-depth", type=float, default=80)
    ap.add_argument("--max-depth", type=float, default=150)
    ap.add_argument("--snv-rate", type=float, default=0.3,
                    help="fraction of targets carrying one SNV")
    ap.add_argument("--het-balance", type=float, default=0.5,
                    help="expected BAF of a balanced het SNV (real data: ~0.48, reference bias)")
    ap.add_argument("--min-purity", type=float, default=0.4)
    ap.add_argument("--max-purity", type=float, default=0.95)
    ap.add_argument("--max-clones", type=int, default=2, choices=[1, 2, 3],
                    help="tumors get 1..max-clones clones (3: subclones at ~0.55-0.75 and ~0.25-0.4 of purity)")
    ap.add_argument("--min-clone", type=float, default=0.15,
                    help="smallest simulated clone cell fraction (only used for the 3rd clone)")
    ap.add_argument("--min-long", type=int, default=10)
    ap.add_argument("--max-long", type=int, default=30)
    ap.add_argument("--cohorts", default="germline,tumor_normal,tumor_only")
    ap.add_argument("--offtarget-bin", type=int, default=100000,
                    help="off-target bin length in bp for tumor-normal and tumor-only; 0 = no off-targets")
    ap.add_argument("--offtarget-depth", type=float, default=0.05,
                    help="mean off-target depth (x); per-sample depth is U(0.6, 1.4) x this")
    ap.add_argument("--read-len", type=int, default=150, help="read length for off-target read counts")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    cyto = read_cytobands(args.cytobands)
    chroms, starts, ends, gc, args.spacing = make_bed(cyto, args.targets, rng)
    n = len(chroms)
    chrom_idx = {c: np.where(chroms == c)[0] for c in np.unique(chroms)}
    global ARM
    new_arm = np.ones(n, bool)
    new_arm[1:] = (chroms[1:] != chroms[:-1]) | (starts[1:] - starts[:-1] > 2 * args.spacing)
    ARM = np.cumsum(new_arm)
    efficiency = rng.gamma(20, 1 / 20.0, n)
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "bed.bed"), "w") as fh:
        for i in range(n):
            fh.write("%s\t%d\t%d\t%.2f\n" % (chroms[i], starts[i], ends[i], gc[i]))
    print("bed: %d targets, spacing %d bp" % (n, args.spacing))

    def depth():
        return float(rng.uniform(args.min_depth, args.max_depth))

    cohorts = args.cohorts.split(",")

    off = None
    if args.offtarget_bin > 0 and ("tumor_normal" in cohorts or "tumor_only" in cohorts):
        # separate random stream: on-target data do not change with off-targets
        orng = np.random.default_rng([args.seed, 7])
        oc, os_, oe, ogc = make_offtarget_bed(cyto, args.offtarget_bin, orng)
        near = nearest_target(oc, (os_ + oe) // 2, chroms, starts, chrom_idx)
        oeff = orng.gamma(5, 1 / 5.0, len(oc))
        with open(os.path.join(args.out, "offtarget.bed"), "w") as fh:
            for i in range(len(oc)):
                fh.write("%s\t%d\t%d\t%.2f\n" % (oc[i], os_[i], oe[i], ogc[i]))
        print("off-target bed: %d bins of %d bp" % (len(oc), args.offtarget_bin))

        def off_cov(samples):
            return [simulate_offtarget(s, args.offtarget_depth * float(orng.uniform(0.6, 1.4)), oeff,
                                       near, args.offtarget_bin, args.read_len, orng) for s in samples]
        off = (oc, os_, oe, off_cov)

    if "germline" in cohorts:
        d = os.path.join(args.out, "germline")
        os.makedirs(d, exist_ok=True)
        samples = [new_germline("GL%02d" % i, chroms, chrom_idx, rng) for i in range(1, args.n + 1)]
        covs = [simulate_coverage(s, depth(), efficiency, rng) for s in samples]
        write_cov(os.path.join(d, "normal.cov"), chroms, starts, ends, samples, covs)
        write_truth(d, chroms, starts, ends,
                    [(s.name, e) for s in samples for e in s.events],
                    [(s.name, s.sex, 0, 0, "", "") for s in samples])
        print("germline: %d samples" % len(samples))

    for mode in ("tumor_normal", "tumor_only"):
        if mode not in cohorts:
            continue
        d = os.path.join(args.out, mode)
        os.makedirs(os.path.join(d, "bafs"), exist_ok=True)
        prefix = "TN" if mode == "tumor_normal" else "TO"
        normals, tumors, truth_rows, sample_rows = [], [], [], []
        for i in range(1, args.n + 1):
            nrm = new_germline("%s%02d_N" % (prefix, i), chroms, chrom_idx, rng)
            tum, pur, ncl, fr = add_somatic(nrm, "%s%02d_T" % (prefix, i), chroms, chrom_idx, rng, args)
            normals.append(nrm)
            tumors.append(tum)
            snvs = make_snvs(n, rng, args.snv_rate)
            if mode == "tumor_normal":
                write_baf(os.path.join(d, "bafs", nrm.name + ".tsv"), nrm, nrm, snvs, chroms, starts, depth(), rng, args.het_balance)
            write_baf(os.path.join(d, "bafs", tum.name + ".tsv"), tum, nrm, snvs, chroms, starts, depth(), rng, args.het_balance)
            sample_rows.append((nrm.name, nrm.sex, 0, 0, "", ""))
            sample_rows.append((tum.name, tum.sex, pur, ncl, ";".join(map(str, fr)), nrm.name))
            truth_rows += [(nrm.name, e) for e in nrm.events]
            truth_rows += [(tum.name, e) for e in tum.events]
        ncov = [simulate_coverage(s, depth(), efficiency, rng) for s in normals]
        tcov = [simulate_coverage(s, depth(), efficiency, rng) for s in tumors]
        if mode == "tumor_normal":
            write_cov(os.path.join(d, "normal.cov"), chroms, starts, ends, normals, ncov)
            write_cov(os.path.join(d, "tumor.cov"), chroms, starts, ends, tumors, tcov)
            if off:
                write_cov(os.path.join(d, "normal_offtarget.cov"), *off[:3], normals, off[3](normals))
                write_cov(os.path.join(d, "tumor_offtarget.cov"), *off[:3], tumors, off[3](tumors))
            with open(os.path.join(d, "pairs.txt"), "w") as fh:
                for nrm, tum in zip(normals, tumors):
                    fh.write("%s,%s\n" % (tum.name, nrm.name))
        else:
            # --onlyTumor runs in the germline framework: the normals are the
            # background, the tumors are mixed into the same file.
            write_cov(os.path.join(d, "normal.cov"), chroms, starts, ends,
                      normals + tumors, ncov + tcov)
            if off:
                write_cov(os.path.join(d, "normal_offtarget.cov"), *off[:3], normals + tumors,
                          off[3](normals + tumors))
        write_truth(d, chroms, starts, ends, truth_rows, sample_rows)
        print("%s: %d tumors" % (mode, len(tumors)))


if __name__ == "__main__":
    main()
