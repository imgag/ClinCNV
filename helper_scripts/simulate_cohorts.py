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
        self.large = []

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


def add_somatic(normal, name, chroms, chrom_idx, rng, args, large=None):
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
    if large is not None:
        place_large_events(t, free, fractions, n_clones, large)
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



LARGE_STATES = [(1, 0), (2, 1), (2, 0), (2, 2), (3, 1)]


def large_event_plan(args, rng, recurrent):
    """Whole-arm / whole-chromosome CNAs of one tumor: `recurrent` (cohort-level list of
    (arms, major, minor)) each with probability --recurrent-freq, plus --arm-cnas random ones."""
    plan = [(arms, major, minor, 0, "recurrent_focal" if isinstance(arms, tuple) else "recurrent")
            for arms, major, minor in recurrent if rng.random() < args.recurrent_freq]
    used = set(a for p in plan if not isinstance(p[0], tuple) for a in p[0])
    arm_ids = sorted(ARM_TARGETS)
    for _ in range(args.arm_cnas):
        for _ in range(50):
            a = arm_ids[rng.integers(len(arm_ids))]
            arms = [a]
            if rng.random() < 0.5:  # whole chromosome: both arms of a's chromosome
                arms = [b for b in arm_ids if ARM_CHROM[b] == ARM_CHROM[a]]
            if not used.intersection(arms):
                break
        else:
            continue
        used.update(arms)
        major, minor = LARGE_STATES[rng.integers(len(LARGE_STATES))]
        plan.append((arms, major, minor, -1, "chromosome" if len(arms) > 1 else "arm"))
    return plan


def place_large_events(t, free, fractions, n_clones, large):
    """Put the planned arm/chromosome events into tumor t. Targets already taken
    (germline CNVs) are skipped, so an event is written as runs of free targets."""
    plan, rng = large
    for arms, major, minor, clone, kind in plan:
        if clone < 0:
            clone = int(rng.integers(n_clones)) if rng.random() < 0.3 else 0
        f = fractions[clone]
        if isinstance(arms, tuple):  # recurrent focal event: (first target, length)
            idx = np.arange(arms[0], arms[0] + arms[1])
        else:
            idx = np.concatenate([ARM_TARGETS[a] for a in arms])
        idx = idx[free[idx]]
        if len(idx) == 0:
            continue
        free[idx] = False
        t.hapA[idx] = (1 - f) * 1 + f * major
        t.hapB[idx] = (1 - f) * 1 + f * minor
        breaks = np.where((np.diff(idx) != 1) | (ARM[idx[1:]] != ARM[idx[:-1]]))[0] + 1
        for seg in np.split(idx, breaks):
            t.events.append(("somatic", seg, major, minor, f, clone))
            t.large.append((seg, kind))


def add_somatic_wgd(normal, name, chroms, chrom_idx, rng, args):
    """Tetraploid tumor (clonal whole genome doubling) without any diploid region.

    Every tumor cell is 2/2 outside CNAs. Pre-WGD events happen in the diploid
    ancestor and are doubled (1/0 -> 2/0, 2/0 -> 4/0, 2/1 -> 4/2), so they are
    clonal. Post-WGD events change one copy of a 2/2 genome (3/2, 2/1, 3/1 two
    events; never 1/1, which would be a diploid anchor) and can be subclonal.
    hapA/hapB are expected copies over all cells: normal cells (1 - purity) 1/1,
    main clone cells outside the subclone 2/2 (or the pre-WGD state), subclone
    cells the event state."""
    t = Sample(name, normal.sex, len(chroms))
    t.hapA, t.hapB = normal.hapA.copy(), normal.hapB.copy()
    t.events = list(normal.events)
    free = normal.free.copy()
    for ev in normal.events:
        free[ev[1]] = False
    purity = round(float(rng.uniform(args.min_purity, args.max_purity)), 3)
    fractions = [purity]
    if rng.random() < 0.5:
        fractions.append(round(purity * float(rng.uniform(0.35, 0.65)), 3))
    # baseline: all autosomal targets of tumor cells are 2/2 (normal cells 1/1)
    auto = np.zeros(len(chroms), bool)
    for c in AUTOSOMES:
        auto[chrom_idx.get(c, [])] = True
    base = auto & free
    t.hapA[base] = (1 - purity) * 1 + purity * 2
    t.hapB[base] = (1 - purity) * 1 + purity * 2
    t.wgd_base = base.copy()
    # chrX/Y of tumor cells are doubled too
    for c in ("chrX", "chrY"):
        idx = chrom_idx.get(c, [])
        t.hapA[idx] = normal.hapA[idx] * (1 + purity)
        t.hapB[idx] = normal.hapB[idx] * (1 + purity)
    spacing = args.spacing
    n_events = int(rng.integers(args.min_long, args.max_long + 1))
    for _ in range(n_events):
        mb = rng.uniform(2, 20)
        length = max(int(mb * 1e6 / spacing), 15)
        if rng.random() < args.wgd_pre_fraction:
            major, minor = [(2, 0), (2, 0), (4, 0), (4, 2)][rng.integers(4)]
            clone, f = 0, purity
        else:
            major, minor = [(3, 2), (2, 1), (2, 1), (3, 2), (3, 1), (4, 2)][rng.integers(6)]
            clone = 1 if (len(fractions) == 2 and rng.random() < 0.4) else 0
            f = fractions[clone]
        seg = pick_segment(free, chrom_idx, AUTOSOMES, length, rng)
        if seg is None:
            continue
        t.hapA[seg] = (1 - purity) * 1 + (purity - f) * 2 + f * major
        t.hapB[seg] = (1 - purity) * 1 + (purity - f) * 2 + f * minor
        t.wgd_base[seg] = False
        t.events.append(("somatic", seg, major, minor, f, clone))
    for _ in range(2):  # homozygous deletions, clonal
        seg = pick_segment(free, chrom_idx, AUTOSOMES, int(rng.integers(10, 16)), rng)
        if seg is not None:
            t.hapA[seg] = t.hapB[seg] = 1 - purity
            t.wgd_base[seg] = False
            t.events.append(("somatic", seg, 0, 0, purity, 0))
    for _ in range(2):  # high-copy amplifications, clonal
        cn = int(rng.integers(10, 15))
        seg = pick_segment(free, chrom_idx, AUTOSOMES, int(rng.integers(10, 16)), rng)
        if seg is not None:
            t.hapA[seg] = (1 - purity) + purity * (cn - 2)
            t.hapB[seg] = (1 - purity) + purity * 2
            t.wgd_base[seg] = False
            t.events.append(("somatic", seg, cn - 2, 2, purity, 0))
    t.wgd = True
    return t, purity, len(fractions), fractions


def somatic_state(tumor, purity, fractions):
    """Per target: (cell fraction, major, minor) of the tumor clone state used to
    place somatic SNVs; targets without a CNA get the baseline (1/1, or 2/2 if WGD)."""
    n = len(tumor.hapA)
    wgd = getattr(tumor, "wgd", False)
    f = np.full(n, purity)
    a = np.full(n, 2 if wgd else 1)
    b = np.full(n, 2 if wgd else 1)
    for origin, seg, major, minor, frac, clone in tumor.events:
        if origin == "somatic":
            f[seg], a[seg], b[seg] = frac, major, minor
    return f, a, b


def write_somatic_snvs(path, tumor, purity, fractions, chroms, starts, depth, rng, args):
    """Somatic SNVs of a tumor, ClinCNV BAF format (<tumor>_somatic.tsv).

    Clonal SNVs (in all tumor cells): with WGD, a fraction --wgd-pre-snv arose
    before the doubling and sits on all copies of its haplotype that came from
    the doubling (multiplicity 2 on a 2/2 genome), the others on one copy.
    Without WGD a clonal SNV sits on one copy, or (half of the time, in gained
    regions) on all copies of the gained haplotype. Subclonal SNVs: in a
    simulated subclone or in a small private cell fraction, one copy."""
    n = len(chroms)
    k = min(args.somatic_snvs, n)
    idx = np.sort(rng.choice(n, k, replace=False))
    f_ev, a_ev, b_ev = somatic_state(tumor, purity, fractions)
    wgd = getattr(tumor, "wgd", False)
    auto = np.isin(chroms[idx], AUTOSOMES)
    with open(path, "w") as fh:
        for j, i in enumerate(idx):
            if not auto[j]:
                continue
            on_a = rng.random() < 0.5
            copies = a_ev[i] if on_a else b_ev[i]
            if copies == 0:
                continue
            r = rng.random()
            if r < 0.6:  # clonal
                cells = purity
                if wgd:
                    if rng.random() < args.wgd_pre_snv:
                        m = min(copies, 2) if copies <= 2 else (copies if f_ev[i] >= purity and copies % 2 == 0 else 2)
                    else:
                        m = 1
                else:
                    m = copies if (copies > 1 and rng.random() < 0.5) else 1
                # an SNV in a subclonal CNA region: the CNA cells carry 'copies', others the baseline
                if f_ev[i] < purity:
                    base = 2 if wgd else 1
                    mut = (purity - f_ev[i]) * min(m, base) + f_ev[i] * min(m, copies)
                else:
                    mut = cells * m
            else:  # subclonal, one copy
                if len(fractions) > 1 and rng.random() < 0.5:
                    cells = fractions[1]
                else:
                    cells = purity * float(rng.uniform(0.1, 0.35))
                mut = cells * 1
            tot = tumor.hapA[i] + tumor.hapB[i]
            if tot <= 0:
                continue
            vaf = min(mut / tot, 1.0)
            dp = rng.poisson(depth * tot / 2.0)
            if dp < 10:
                continue
            alt = rng.binomial(dp, vaf)
            if alt < 3:
                continue
            pos = starts[i] + 30
            fh.write("%s\t%d\t%d\t%s_%d\t%.4f\t%d\n" % (chroms[i], pos, pos, chroms[i], pos, alt / dp, dp))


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



def noisy_somatic_coverage(normals, tumors, efficiency, depth, args, folder, stream):
    """Coverage of a somatic cohort with systematic noise (own random stream; the
    depths still come from depth() so the call sequence of the main stream is kept).
    log efficiency of a sample = log(shared efficiency) + sum_k w_k * P_k (+ tumor profile)."""
    nrng = np.random.default_rng([args.seed, 23, stream])
    n = len(efficiency)
    K = args.somatic_noise_factors
    profiles = [nrng.normal(0, args.somatic_noise_sd, n) for _ in range(K)]
    tumor_profile = nrng.normal(0, args.tumor_batch_sd, n) if args.tumor_batch_sd > 0 else np.zeros(n)
    rows = []

    def cov(s, is_tumor):
        w = nrng.normal(0, 1, K)
        logeff = sum((w[k] * profiles[k] for k in range(K)), np.zeros(n))
        if is_tumor:
            logeff = logeff + tumor_profile
        rows.append((s.name, ";".join("%.3f" % x for x in w)))
        return nrng.poisson(depth() * efficiency * np.exp(logeff) * s.total() / 2.0)

    ncov = [cov(s, False) for s in normals]
    tcov = [cov(s, True) for s in tumors]
    with open(os.path.join(folder, "noise_weights.tsv"), "w") as fh:
        fh.write("sample\tfactor_weights\n")
        for r in rows:
            fh.write("%s\t%s\n" % r)
    return ncov, tcov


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
        fh.write("sample\tsex\tpurity\tn_clones\tcell_fractions\tpaired_normal\twgd\n")
        for r in samples_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(folder, "truth_cnvs.tsv"), "w") as fh:
        fh.write("sample\tchr\tstart\tend\tn_targets\torigin\tmajor_cn\tminor_cn\t"
                 "total_cn\tcell_fraction\tclone\n")
        for name, (origin, seg, major, minor, f, clone) in rows:
            fh.write("%s\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%.3f\t%d\n" % (
                name, chroms[seg[0]], starts[seg[0]], ends[seg[-1]], len(seg),
                origin, major, minor, major + minor, f, clone))


def batched_germline(samples, chroms, chrom_idx, efficiency, depth, rng, args, folder):
    """Germline cohort with batch effects and outlier samples.

    Each batch multiplies the shared target efficiency by its own lognormal
    per-target profile (sd --batch-sd), the kind of target-specific shift a
    new capture lot or protocol produces (GC normalisation cannot remove it).
    Outliers belong to one batch (their truth) but are degraded:
      noisy        extra per-target lognormal noise, sd 0.15
      noisy_strong extra per-target lognormal noise, sd 0.30
      mixed        efficiency is 60% own batch, 40% another batch (log scale)
      lowdepth     depth 10-20x
      wavy         smooth multiplicative wave along the genome (amplitude ~0.25 on the log
                   scale, a few Mb wavelength), like a degraded or badly amplified library
    Uses its own random stream, so germline CNVs do not change with batches.
    """
    brng = np.random.default_rng([args.seed, 17])
    n = len(chroms)
    nb = max(1, args.batches)
    profiles = [brng.normal(0, args.batch_sd, n) for _ in range(nb)]
    rows, covs = [], []
    for i, s in enumerate(samples):
        b = i % nb
        covs.append(simulate_coverage(s, depth(), efficiency * np.exp(profiles[b]), brng))
        rows.append((s.name, b + 1, "none"))
    types = ["noisy", "mixed", "lowdepth", "noisy_strong", "wavy"]
    for j in range(args.outliers):
        s = new_germline("GLO%02d" % (j + 1), chroms, chrom_idx, brng)
        b = int(brng.integers(nb))
        t = types[j % len(types)]
        logeff = profiles[b].copy()
        dep = depth()
        if t == "noisy":
            logeff += brng.normal(0, 0.15, n)
        elif t == "noisy_strong":
            logeff += brng.normal(0, 0.30, n)
        elif t == "mixed" and nb > 1:
            other = (b + 1 + int(brng.integers(nb - 1))) % nb
            logeff = 0.6 * profiles[b] + 0.4 * profiles[other]
        elif t == "lowdepth":
            dep = float(brng.uniform(10, 20))
        elif t == "wavy":
            # random walk smoothed over ~30 targets, scaled to sd 0.25
            w = np.convolve(np.cumsum(brng.normal(0, 1, n + 60)), np.ones(30) / 30, "same")[30:30 + n]
            w = w - np.convolve(w, np.ones(301) / 301, "same")
            logeff += 0.25 * w / w.std()
        covs.append(simulate_coverage(s, dep, efficiency * np.exp(logeff), brng))
        samples.append(s)
        rows.append((s.name, b + 1, t))
    with open(os.path.join(folder, "batches.tsv"), "w") as fh:
        fh.write("sample\tbatch\toutlier_type\n")
        for r in rows:
            fh.write("%s\t%d\t%s\n" % r)
    return samples, covs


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
    ap.add_argument("--wgd-tumors", type=int, default=0,
                    help="the first K tumors of each somatic cohort are tetraploid (whole genome doubling, no diploid region)")
    ap.add_argument("--wgd-pre-fraction", type=float, default=0.3,
                    help="fraction of CNAs of a WGD tumor that happened before the doubling (2/0, 4/0, 4/2)")
    ap.add_argument("--wgd-pre-snv", type=float, default=0.5,
                    help="fraction of clonal somatic SNVs of a WGD tumor that arose before the doubling")
    ap.add_argument("--somatic-snvs", type=int, default=0,
                    help="somatic SNVs per tumor, written to bafs/<tumor>_somatic.tsv (0 = none)")
    ap.add_argument("--offtarget-bin", type=int, default=100000,
                    help="off-target bin length in bp for tumor-normal and tumor-only; 0 = no off-targets")
    ap.add_argument("--offtarget-depth", type=float, default=0.05,
                    help="mean off-target depth (x); per-sample depth is U(0.6, 1.4) x this")
    ap.add_argument("--read-len", type=int, default=150, help="read length for off-target read counts")
    ap.add_argument("--batches", type=int, default=1,
                    help="germline cohort only: number of batches with their own per-target efficiency "
                         "profile (1 = no batch effect, cohort unchanged)")
    ap.add_argument("--batch-sd", type=float, default=0.15,
                    help="sd of the per-target log-efficiency shift of each batch")
    ap.add_argument("--outliers", type=int, default=0,
                    help="germline cohort only: extra low-quality samples (cycled types: noisy, mixed, "
                         "lowdepth, noisy_strong, wavy), each made from one batch; written to batches.tsv")
    ap.add_argument("--arm-cnas", type=int, default=0,
                    help="somatic cohorts: whole-arm (50%%) or whole-chromosome CNAs per tumor "
                         "(1/0, 2/1, 2/0, 2/2, 3/1; 30%% in a random clone, else clonal)")
    ap.add_argument("--recurrent-arms", type=int, default=0,
                    help="somatic cohorts: number of cohort-level recurrent arm/chromosome CNAs "
                         "(same region and state in many tumors, clonal)")
    ap.add_argument("--recurrent-focal", type=int, default=0,
                    help="somatic cohorts: number of cohort-level recurrent focal CNAs of 12 targets "
                         "(alternating 7/1 amplification and 0/0 deletion, clonal), same frequency")
    ap.add_argument("--recurrent-freq", type=float, default=0.5,
                    help="probability that a tumor carries each recurrent CNA")
    ap.add_argument("--somatic-noise-factors", type=int, default=0,
                    help="somatic cohorts: K latent per-target log-efficiency profiles (sd --somatic-noise-sd); "
                         "each sample (tumors and normals) gets its own N(0,1) weight per profile, "
                         "systematic noise that does not cancel in tumor/normal ratios")
    ap.add_argument("--somatic-noise-sd", type=float, default=0.1)
    ap.add_argument("--tumor-batch-sd", type=float, default=0.0,
                    help="somatic cohorts: one per-target log-efficiency profile shared by all tumors "
                         "(e.g. FFPE vs blood), sd of that profile")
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
    global ARM_TARGETS, ARM_CHROM
    ARM_TARGETS, ARM_CHROM = {}, {}
    for a in np.unique(ARM):
        idx = np.where(ARM == a)[0]
        if chroms[idx[0]] in AUTOSOMES and len(idx) >= 20:
            ARM_TARGETS[a], ARM_CHROM[a] = idx, chroms[idx[0]]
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
        if args.batches <= 1 and args.outliers == 0:
            covs = [simulate_coverage(s, depth(), efficiency, rng) for s in samples]
        else:
            samples, covs = batched_germline(samples, chroms, chrom_idx, efficiency, depth, rng, args, d)
        write_cov(os.path.join(d, "normal.cov"), chroms, starts, ends, samples, covs)
        write_truth(d, chroms, starts, ends,
                    [(s.name, e) for s in samples for e in s.events],
                    [(s.name, s.sex, 0, 0, "", "", 0) for s in samples])
        print("germline: %d samples" % len(samples))

    for mode in ("tumor_normal", "tumor_only"):
        if mode not in cohorts:
            continue
        d = os.path.join(args.out, mode)
        os.makedirs(os.path.join(d, "bafs"), exist_ok=True)
        prefix = "TN" if mode == "tumor_normal" else "TO"
        normals, tumors, truth_rows, sample_rows = [], [], [], []
        large_mode = args.arm_cnas > 0 or args.recurrent_arms > 0 or args.recurrent_focal > 0
        if large_mode:
            # own random stream: without these options the cohort is unchanged
            lrng = np.random.default_rng([args.seed, 19, 0 if mode == "tumor_normal" else 1])
            arm_ids = sorted(ARM_TARGETS)
            recurrent = []
            for _, a in zip(range(args.recurrent_arms), lrng.permutation(arm_ids)):
                arms = [a]
                if lrng.random() < 0.3:
                    arms = [b for b in arm_ids if ARM_CHROM[b] == ARM_CHROM[a]]
                if any(a2 in r[0] for r in recurrent for a2 in arms):
                    continue
                major, minor = [(2, 1), (1, 0)][len(recurrent) % 2]
                recurrent.append((arms, major, minor))
            taken = set(a for r in recurrent for a in r[0])
            free_arms = [a for a in arm_ids if a not in taken and len(ARM_TARGETS[a]) > 60]
            for j, a in zip(range(args.recurrent_focal), lrng.permutation(free_arms)):
                first = ARM_TARGETS[a][int(lrng.integers(5, len(ARM_TARGETS[a]) - 20))]
                major, minor = [(7, 1), (0, 0)][j % 2]
                recurrent.append(((int(first), 12), major, minor))
        for i in range(1, args.n + 1):
            nrm = new_germline("%s%02d_N" % (prefix, i), chroms, chrom_idx, rng)
            large = (large_event_plan(args, lrng, recurrent), lrng) if large_mode else None
            tum, pur, ncl, fr = add_somatic(nrm, "%s%02d_T" % (prefix, i), chroms, chrom_idx, rng, args, large)
            # WGD tumors and somatic SNVs use their own random streams: without them the cohort is unchanged
            if i <= args.wgd_tumors:
                wrng = np.random.default_rng([args.seed, 11, i, 0 if mode == "tumor_normal" else 1])
                tum, pur, ncl, fr = add_somatic_wgd(nrm, tum.name, chroms, chrom_idx, wrng, args)
            normals.append(nrm)
            tumors.append(tum)
            snvs = make_snvs(n, rng, args.snv_rate)
            if mode == "tumor_normal":
                write_baf(os.path.join(d, "bafs", nrm.name + ".tsv"), nrm, nrm, snvs, chroms, starts, depth(), rng, args.het_balance)
            write_baf(os.path.join(d, "bafs", tum.name + ".tsv"), tum, nrm, snvs, chroms, starts, depth(), rng, args.het_balance)
            sample_rows.append((nrm.name, nrm.sex, 0, 0, "", "", 0))
            if args.somatic_snvs > 0:
                srng = np.random.default_rng([args.seed, 13, i, 0 if mode == "tumor_normal" else 1])
                write_somatic_snvs(os.path.join(d, "bafs", tum.name + "_somatic.tsv"), tum, pur, fr,
                                   chroms, starts, float(srng.uniform(args.min_depth, args.max_depth)), srng, args)
            sample_rows.append((tum.name, tum.sex, pur, ncl, ";".join(map(str, fr)), nrm.name,
                                1 if getattr(tum, "wgd", False) else 0))
            truth_rows += [(nrm.name, e) for e in nrm.events]
            truth_rows += [(tum.name, e) for e in tum.events]
        if args.somatic_noise_factors > 0 or args.tumor_batch_sd > 0:
            ncov, tcov = noisy_somatic_coverage(normals, tumors, efficiency, depth, args, d,
                                                0 if mode == "tumor_normal" else 1)
        else:
            ncov = [simulate_coverage(s, depth(), efficiency, rng) for s in normals]
            tcov = [simulate_coverage(s, depth(), efficiency, rng) for s in tumors]
        if large_mode:
            with open(os.path.join(d, "truth_large_events.tsv"), "w") as fh:
                fh.write("sample\tchr\tstart\tend\tn_targets\tkind\n")
                for tum in tumors:
                    for seg, kind in tum.large:
                        fh.write("%s\t%s\t%d\t%d\t%d\t%s\n" % (tum.name, chroms[seg[0]], starts[seg[0]],
                                                              ends[seg[-1]], len(seg), kind))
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
