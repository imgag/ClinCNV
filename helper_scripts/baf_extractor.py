#!/usr/bin/env python3
"""Write ClinCNV B-allele frequency (BAF) files from VCF (and optionally BAM) files.

Output (one file per sample, named <sample>.tsv, no header, as ClinCNV's --bafFolder expects):

    chr \t start \t end \t chr_pos \t altAlleleFrequency \t depth

plus an IGV track <sample>_baf.igv next to it (unless --no-igv).

Allele counts are taken from whatever the variant caller wrote, in this order:
  AD (GATK HaplotypeCaller, Mutect2, DeepVariant, Strelka2 germline, bcftools -a AD,
  Octopus), RD + single-value AD (VarScan2), RO/AO (FreeBayes), <REF>U/<ALT>U tier-1
  counts (Strelka2 somatic), ADF + ADR or DP4 (bcftools/samtools), NR/NV (Platypus),
  and as a last resort an allele frequency (FORMAT AF, VAF, FREQ) times FORMAT DP.
  For single-sample VCFs the INFO fields DP4, RO/AO and DP are used too.
  --ref-count-field/--alt-count-field/--vaf-field/--depth-field override the search.

Modes:
  vcf          one sample: BAF at its heterozygous SNVs (all SNVs with --all-genotypes).
  pair         tumor-normal: sites where the normal is heterozygous (normal VCF), BAF of
               the normal and of the tumor at these sites. The tumor counts come from a
               tumor VCF that genotypes those sites (germline calling on the tumor, a
               joint/multi-sample VCF, Mutect2 --genotype-germline-sites, VarScan2
               somatic) or, better, straight from the tumor BAM (--tumor-bam, needs pysam).
  tumor-only   BAF of a tumor at the sites of a panel of common germline SNPs, from the
               tumor BAM (recommended: also gives homozygous sites) or a tumor VCF.
  build-panel  panel of common biallelic SNVs (population AF >= --min-af) from a
               population sites VCF such as GATK's af-only-gnomad, optionally restricted
               to a target BED.

Somatic SNVs (pair and tumor-only, --somatic-vcf): the somatic SNVs of the tumor (Mutect2,
Strelka2, VarScan2 somatic, ... ; PASS only unless --somatic-keep-filtered) are written to a
separate file <tumor>_somatic.tsv (same 6 columns) next to <tumor>.tsv. ClinCNV uses them only
for the whole genome duplication score in the output header, never for calling. Counts come
from --tumor-bam when given, else from the tumor column of the somatic VCF.

Examples:
  baf_extractor.py vcf --vcf normal.vcf.gz --out bafs/Normal1.tsv
  baf_extractor.py pair --normal-vcf normal.vcf.gz --tumor-bam tumor.bam \\
      --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv
  baf_extractor.py build-panel --vcf af-only-gnomad.hg38.vcf.gz --bed targets.bed \\
      --min-af 0.01 --out common_snps_hg38.tsv.gz
  baf_extractor.py tumor-only --panel common_snps_hg38.tsv.gz --tumor-bam tumor.bam \\
      --out bafs/Tumor1.tsv
  baf_extractor.py pair --normal-vcf normal.vcf.gz --tumor-bam tumor.bam \\
      --normal-out bafs/Normal1.tsv --tumor-out bafs/Tumor1.tsv --somatic-vcf mutect2.filtered.vcf.gz

The 1.x call `baf_extractor.py input.vcf output.tsv minQual` still works and runs `vcf`
mode (the output is now the final 6-column ClinCNV format, no awk step needed).
"""

__author__ = "gdemidov"

import argparse
import bisect
import gzip
import io
import os
import sys
from typing import Dict, Iterator, List, Optional, Tuple

BASES = {"A", "C", "G", "T"}
SYMBOLIC_NON_REF = {"<NON_REF>", "<*>", "*"}
PRIMARY_CHROMOSOMES = {str(i) for i in range(1, 23)} | {"X", "Y"}


def log(message: str) -> None:
    sys.stderr.write("[baf_extractor] " + message + "\n")


def die(message: str) -> None:
    log("ERROR: " + message)
    sys.exit(1)


# ------------------------------------------------------------------ files ----

def open_text(path: str):
    """Open plain or gzip/bgzip-compressed text ('-' for stdin), decided by the magic bytes."""
    if path == "-":
        stream = sys.stdin.buffer
        if stream.peek(2)[:2] == b"\x1f\x8b":
            return io.TextIOWrapper(gzip.GzipFile(fileobj=stream))
        return io.TextIOWrapper(stream)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "r")


def open_output(path: str):
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    if path.endswith(".gz"):
        return gzip.open(path, "wt")
    return open(path, "w")


def chrom_key(chrom: str) -> str:
    """Chromosome name without 'chr' prefix, so hg19 '1' and 'chr1' match."""
    c = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return "M" if c == "MT" else c


def chrom_out(chrom: str) -> str:
    """Chromosome name as written to BAF files (ClinCNV uses the chr prefix)."""
    return "chr" + chrom_key(chrom)


# -------------------------------------------------------------------- VCF ----

class VcfRecord:
    __slots__ = ("chrom", "pos", "ref", "alts", "qual", "filter", "info_raw", "format", "samples", "_info")

    def __init__(self, fields: List[str]):
        self.chrom = fields[0]
        self.pos = int(fields[1])
        self.ref = fields[3].upper()
        self.alts = [a.upper() for a in fields[4].split(",")] if fields[4] != "." else []
        self.qual = None if fields[5] == "." else float(fields[5])
        self.filter = fields[6]
        self.info_raw = fields[7]
        self.format = fields[8].split(":") if len(fields) > 8 else []
        self.samples = fields[9:]
        self._info = None

    @property
    def info(self) -> Dict[str, str]:
        if self._info is None:
            self._info = {}
            if self.info_raw != ".":
                for item in self.info_raw.split(";"):
                    key, _, value = item.partition("=")
                    self._info[key] = value if _ else "true"
        return self._info

    def sample(self, index: int) -> Dict[str, str]:
        if index >= len(self.samples):
            return {}
        return dict(zip(self.format, self.samples[index].strip().split(":")))

    def biallelic_snv(self) -> Optional[str]:
        """The alternative base of a biallelic SNV, '' for a reference-only site, None otherwise.
        Symbolic gVCF alleles (<NON_REF>, <*>) are ignored."""
        if len(self.ref) != 1 or self.ref not in BASES:
            return None
        alts = [a for a in self.alts if a not in SYMBOLIC_NON_REF and a != "."]
        if not alts:
            if "END" in self.info and self.info["END"] != str(self.pos):
                return None  # gVCF reference block longer than one base
            return ""
        if len(alts) > 1 or len(alts[0]) != 1 or alts[0] not in BASES:
            return None
        return alts[0]

    def passed(self) -> bool:
        return self.filter in ("PASS", ".")


class VcfReader:
    def __init__(self, path: str):
        self.path = path
        self.meta: Dict[str, str] = {}
        self.samples: List[str] = []
        self._fh = open_text(path)
        for line in self._fh:
            if line.startswith("##"):
                key, _, value = line[2:].rstrip("\r\n").partition("=")
                self.meta.setdefault(key, value)
                continue
            if line.startswith("#CHROM"):
                self.samples = line.rstrip("\r\n").split("\t")[9:]
                break
            die("%s: no #CHROM header line, is this a VCF?" % path)

    def close(self) -> None:
        self._fh.close()

    def raw_lines(self) -> Iterator[str]:
        for line in self._fh:
            if line and not line.startswith("#"):
                yield line.rstrip("\r\n")
        self._fh.close()

    def __iter__(self) -> Iterator[VcfRecord]:
        for line in self._fh:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                continue
            yield VcfRecord(fields)
        self._fh.close()

    def sample_index(self, name: Optional[str], role: str, exclude: Optional[int] = None) -> int:
        """Pick the sample column: by name, else by Mutect2's ##tumor_sample/##normal_sample
        header, else a column called TUMOR/NORMAL (Strelka2, VarScan2), else the only one."""
        if not self.samples:
            if role == "panel":
                return -1
            die("%s has no sample columns" % self.path)
        if name is not None:
            if name not in self.samples:
                die("%s: sample %s not found, samples are: %s" % (self.path, name, ", ".join(self.samples)))
            return self.samples.index(name)
        hint = self.meta.get(role + "_sample")
        if hint in self.samples:
            return self.samples.index(hint)
        for i, s in enumerate(self.samples):
            if s.upper() == role.upper():
                return i
        candidates = [i for i in range(len(self.samples)) if i != exclude]
        if len(candidates) == 1:
            return candidates[0]
        die("%s has several samples (%s); choose one with --%s-sample" %
            (self.path, ", ".join(self.samples), role))
        return 0


# ---------------------------------------------------------- allele counts ----

def _num(value: Optional[str]) -> Optional[float]:
    if value is None or value in (".", ""):
        return None
    try:
        return float(value.rstrip("%"))
    except ValueError:
        return None


def _nums(value: Optional[str]) -> Optional[List[float]]:
    if value is None:
        return None
    parts = [_num(v) for v in value.split(",")]
    if not parts or any(p is None for p in parts):
        return None
    return parts


class CountOptions:
    def __init__(self, ref_field=None, alt_field=None, vaf_field=None, depth_field=None):
        self.ref_field = ref_field
        self.alt_field = alt_field
        self.vaf_field = vaf_field
        self.depth_field = depth_field


def allele_counts(rec: VcfRecord, sample: Dict[str, str], alt: str, single_sample: bool,
                  opts: CountOptions) -> Optional[Tuple[float, float]]:
    """(reference reads, alternative reads) of one sample at a biallelic SNV (alt may be ''
    for a reference-only site). None if the VCF has no usable counts."""
    n_alleles = 1 + len(rec.alts)
    alt_index = rec.alts.index(alt) + 1 if alt else None
    info = rec.info if single_sample else {}

    def get(field):
        if field in sample:
            return sample[field]
        return info.get(field)

    def depth():
        if opts.depth_field:
            return _num(get(opts.depth_field))
        for field in ("DP", "SDP", "NR"):
            d = _num(sample.get(field))
            if d is not None:
                return d
        return _num(info.get("DP"))

    def from_vaf(vaf):
        d = depth()
        if vaf is None or d is None:
            return None
        if vaf > 1.0:  # percent, e.g. VarScan2 FREQ=45.2%
            vaf /= 100.0
        alt_n = round(vaf * d)
        return d - alt_n, alt_n

    # user-defined fields first
    if opts.ref_field or opts.alt_field:
        ref_n = _nums(get(opts.ref_field)) if opts.ref_field else None
        alt_n = _nums(get(opts.alt_field)) if opts.alt_field else None
        if alt_n is not None and len(alt_n) > 1 and alt_index is not None and len(alt_n) >= alt_index:
            alt_n = [alt_n[alt_index - 1]]
        if ref_n is not None and alt_n is not None:
            return ref_n[0], alt_n[0]
        if alt_n is not None and depth() is not None:
            return depth() - alt_n[0], alt_n[0]
        return None
    if opts.vaf_field:
        return from_vaf(_num(get(opts.vaf_field)))

    # AD: GATK, Mutect2, DeepVariant, Strelka2 germline, bcftools, Octopus
    ad = _nums(sample.get("AD"))
    if ad is not None:
        if len(ad) == n_alleles:
            return ad[0], (ad[alt_index] if alt_index else sum(ad[1:]))
        rd = _num(sample.get("RD"))
        if len(ad) == 1 and rd is not None:  # VarScan2: RD = ref reads, AD = alt reads
            return rd, ad[0]
        if len(ad) == 1 and not alt:  # reference-only site
            return ad[0], 0.0
    # FreeBayes
    ro, ao = _num(get("RO")), _nums(get("AO"))
    if ro is not None and (ao is not None or not alt):
        return ro, (ao[alt_index - 1] if alt and len(ao) >= alt_index else 0.0)
    # Strelka2 somatic SNVs: tier-1 counts per base
    if alt and rec.ref + "U" in sample and alt + "U" in sample:
        r, a = _nums(sample[rec.ref + "U"]), _nums(sample[alt + "U"])
        if r is not None and a is not None:
            return r[0], a[0]
    # bcftools/samtools
    adf, adr = _nums(sample.get("ADF")), _nums(sample.get("ADR"))
    if adf is not None and adr is not None and len(adf) == n_alleles and len(adr) == n_alleles:
        return adf[0] + adr[0], ((adf[alt_index] + adr[alt_index]) if alt_index else 0.0)
    dp4 = _nums(get("DP4"))
    if dp4 is not None and len(dp4) == 4:
        return dp4[0] + dp4[1], dp4[2] + dp4[3]
    # Platypus
    nr, nv = _num(sample.get("NR")), _nums(sample.get("NV"))
    if nr is not None and nv is not None:
        return nr - nv[0], nv[0]
    # allele frequency x depth (Mutect2 FORMAT AF, DeepVariant VAF, VarScan2 FREQ, ...)
    for field in ("AF", "VAF", "FREQ"):
        if field in sample:
            values = _nums(sample[field])
            if values:
                return from_vaf(values[alt_index - 1] if alt_index and len(values) >= alt_index else values[0])
    if not alt:
        d = depth()
        if d is not None:
            return d, 0.0
    return None


def genotype(sample: Dict[str, str]) -> Optional[str]:
    """'het', 'homref', 'homalt' from GT, None if GT is missing or not called."""
    gt = sample.get("GT")
    if gt is None:
        return None
    alleles = gt.replace("|", "/").split("/")
    if any(a in (".", "") for a in alleles):
        return None
    if len(set(alleles)) > 1:
        return "het"
    return "homref" if alleles[0] == "0" else "homalt"


# -------------------------------------------------------------------- BAM ----

class BamCounter:
    """Reference and alternative read counts at SNV positions, straight from a BAM/CRAM."""

    def __init__(self, path: str, reference: Optional[str], min_mapq: int, min_baseq: int):
        try:
            import pysam
        except ImportError:
            die("reading BAM/CRAM files needs pysam (pip install pysam)")
        self.bam = pysam.AlignmentFile(path, reference_filename=reference)
        self.contigs = {chrom_key(c): c for c in self.bam.references}
        self.min_mapq = min_mapq
        self.min_baseq = min_baseq

    def _keep(self, read) -> bool:
        return not (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate
                    or read.is_qcfail or read.mapping_quality < self.min_mapq)

    def count(self, sites: List[Tuple[str, int, str, str]]) -> Dict[Tuple[str, int], Tuple[int, int]]:
        """sites: (chrom, pos, ref, alt) sorted by position within a chromosome.
        Nearby sites are read in one pass."""
        result = {}
        by_chrom: Dict[str, List[Tuple[int, str, str]]] = {}
        for chrom, pos, ref, alt in sites:
            by_chrom.setdefault(chrom_key(chrom), []).append((pos, ref, alt))
        index = {b: i for i, b in enumerate("ACGT")}
        for key, chrom_sites in by_chrom.items():
            contig = self.contigs.get(key)
            if contig is None:
                continue
            chrom_sites.sort()
            i = 0
            while i < len(chrom_sites):
                j = i
                while (j + 1 < len(chrom_sites) and chrom_sites[j + 1][0] - chrom_sites[j][0] < 2000
                       and chrom_sites[j + 1][0] - chrom_sites[i][0] < 100000):
                    j += 1
                start, end = chrom_sites[i][0] - 1, chrom_sites[j][0]
                acgt = self.bam.count_coverage(contig, start, end, quality_threshold=self.min_baseq,
                                               read_callback=self._keep)
                for pos, ref, alt in chrom_sites[i:j + 1]:
                    offset = pos - 1 - start
                    ref_n = acgt[index[ref]][offset]
                    alt_n = acgt[index[alt]][offset] if alt else 0
                    result[(key, pos)] = (ref_n, alt_n)
                i = j + 1
        return result


# ------------------------------------------------------------------ output ----

class BafWriter:
    def __init__(self, path: str, igv: bool, color: str):
        self.path = path
        self.name = os.path.basename(path)
        for suffix in (".gz", ".tsv", ".txt"):
            if self.name.endswith(suffix):
                self.name = self.name[:-len(suffix)]
        self.out = open_output(path)
        self.igv = None
        self.n = 0
        if igv:
            stem = path[:-3] if path.endswith(".gz") else path
            stem = os.path.splitext(stem)[0]
            self.igv_path = stem + "_baf.igv"
            self.igv = open(self.igv_path, "w")
            self.igv.write("#type=GENE_EXPRESSION\n")
            self.igv.write('#track graphtype=points name="%s BAF" color=%s altColor=%s maxHeightPixels=80:80:80 '
                           "viewLimits=0:1 yLineMark=0.5 yLineOnOff=on\n" % (self.name, color, color))
            self.igv.write("Chromosome\tStart\tEnd\tFeature\t%s\n" % self.name)

    def write(self, chrom: str, pos: int, ref_n: float, alt_n: float) -> None:
        depth = int(round(ref_n + alt_n))
        freq = alt_n / (ref_n + alt_n)
        chrom = chrom_out(chrom)
        feature = "%s_%d" % (chrom, pos)
        self.out.write("%s\t%d\t%d\t%s\t%.4f\t%d\n" % (chrom, pos, pos, feature, freq, depth))
        if self.igv:
            self.igv.write("%s\t%d\t%d\t%s\t%.4f\n" % (chrom, pos - 1, pos, feature, freq))
        self.n += 1

    def close(self) -> None:
        self.out.close()
        message = "%s: %d SNVs" % (self.path, self.n)
        if self.igv:
            self.igv.close()
            message += ", IGV track " + self.igv_path
        log(message)


NORMAL_COLOR = "0,120,0"
TUMOR_COLOR = "120,0,0"


# ------------------------------------------------------------- site sets ----

def is_het(sample: Dict[str, str], counts: Tuple[float, float], args) -> bool:
    gt = genotype(sample)
    if gt is not None:
        return gt == "het"
    total = counts[0] + counts[1]
    return total > 0 and args.het_min <= counts[1] / total <= args.het_max


def read_sites_from_vcf(path: str, sample_name: Optional[str], role: str, args, het_only: bool,
                        apply_filters: bool = True):
    """Biallelic SNVs of one VCF sample with their counts, in file order:
    list of (chrom, pos, ref, alt, (ref_n, alt_n) or None)."""
    reader = VcfReader(path)
    idx = reader.sample_index(sample_name, role)
    single = len(reader.samples) == 1
    opts = count_options(args)
    sites, no_counts = [], 0
    for rec in reader:
        alt = rec.biallelic_snv()
        if not alt:
            continue
        if apply_filters:
            if args.pass_only and not rec.passed():
                continue
            if rec.qual is not None and rec.qual < args.min_qual:
                continue
        sample = rec.sample(idx)
        counts = allele_counts(rec, sample, alt, single, opts)
        if counts is None:
            no_counts += 1
            if het_only and genotype(sample) != "het":
                continue
        elif het_only and not is_het(sample, counts, args):
            continue
        sites.append((rec.chrom, rec.pos, rec.ref, alt, counts))
    if no_counts:
        log("%s: %d SNVs without allele counts in sample %s (fields: AD, RO/AO, DP4, ...)" %
            (path, no_counts, reader.samples[idx]))
    return sites


def read_counts_from_vcf(path: str, sample_name: Optional[str], role: str, args,
                         wanted: Dict[Tuple[str, int], Tuple[str, str]], exclude_name: Optional[str] = None):
    """Counts of one VCF sample at the wanted sites ((chrom key, pos) -> (ref, alt)).
    Reference-only records (ALT '.' or <NON_REF>) count as 0 alternative reads."""
    reader = VcfReader(path)
    exclude = reader.samples.index(exclude_name) if exclude_name in reader.samples else None
    idx = reader.sample_index(sample_name, role, exclude)
    single = len(reader.samples) == 1
    opts = count_options(args)
    result = {}
    for rec in reader:
        key = (chrom_key(rec.chrom), rec.pos)
        site = wanted.get(key)
        if site is None or rec.ref != site[0]:
            continue
        alt = rec.biallelic_snv()
        if alt is None:
            continue
        if alt and alt != site[1]:
            continue
        counts = allele_counts(rec, rec.sample(idx), site[1] if alt else "", single, opts)
        if counts is not None:
            result[key] = counts
    return result, reader.samples[idx]


def read_panel(path: str) -> List[Tuple[str, int, str, str]]:
    """Panel of SNVs: a VCF, or a TSV with chr, pos, ref, alt[, af] (as written by build-panel)."""
    sites = []
    with open_text(path) as fh:
        first = fh.readline()
    if first.startswith("##fileformat=VCF") or first.startswith("#CHROM"):
        for rec in VcfReader(path):
            alt = rec.biallelic_snv()
            if alt:
                sites.append((rec.chrom, rec.pos, rec.ref, alt))
        return sites
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 4:
                die("%s: panel lines need chr, pos, ref, alt" % path)
            ref, alt = f[2].upper(), f[3].upper()
            if ref in BASES and alt in BASES and ref != alt:
                sites.append((f[0], int(f[1]), ref, alt))
    return sites


def count_options(args) -> CountOptions:
    return CountOptions(args.ref_count_field, args.alt_count_field, args.vaf_field, args.depth_field)


def enough_depth(counts, args) -> bool:
    return counts is not None and counts[0] + counts[1] >= max(args.min_depth, 1)


# ------------------------------------------------------------------ modes ----

def run_vcf(args) -> None:
    sites = read_sites_from_vcf(args.vcf, args.sample, "normal", args, het_only=not args.all_genotypes)
    writer = BafWriter(args.out, not args.no_igv, NORMAL_COLOR)
    for chrom, pos, ref, alt, counts in sites:
        if enough_depth(counts, args):
            writer.write(chrom, pos, *counts)
    writer.close()


def run_pair(args) -> None:
    if not args.tumor_vcf and not args.tumor_bam:
        die("pair mode needs --tumor-vcf or --tumor-bam")
    sites = read_sites_from_vcf(args.normal_vcf, args.normal_sample, "normal", args, het_only=True)
    log("%s: %d heterozygous SNVs in the normal" % (args.normal_vcf, len(sites)))
    normal_name = args.normal_sample
    if normal_name is None:
        reader = VcfReader(args.normal_vcf)
        normal_name = reader.samples[reader.sample_index(None, "normal")]
        reader.close()

    if args.normal_bam:
        counter = BamCounter(args.normal_bam, args.reference, args.min_mapq, args.min_baseq)
        bam_counts = counter.count([(c, p, r, a) for c, p, r, a, _ in sites])
        sites = [(c, p, r, a, bam_counts.get((chrom_key(c), p))) for c, p, r, a, _ in sites]
    sites = [s for s in sites if enough_depth(s[4], args)]

    if args.tumor_bam:
        counter = BamCounter(args.tumor_bam, args.reference, args.min_mapq, args.min_baseq)
        tumor_counts = counter.count([(c, p, r, a) for c, p, r, a, _ in sites])
    else:
        wanted = {(chrom_key(c), p): (r, a) for c, p, r, a, _ in sites}
        same_file = os.path.abspath(args.tumor_vcf) == os.path.abspath(args.normal_vcf)
        tumor_counts, tumor_name = read_counts_from_vcf(
            args.tumor_vcf, args.tumor_sample, "tumor", args, wanted,
            exclude_name=normal_name if same_file else None)
        if same_file and tumor_name == normal_name:
            die("tumor and normal are the same sample column; use --tumor-sample/--normal-sample")

    normal_out = BafWriter(args.normal_out, not args.no_igv, NORMAL_COLOR)
    tumor_out = BafWriter(args.tumor_out, not args.no_igv, TUMOR_COLOR)
    for chrom, pos, ref, alt, counts in sites:
        t = tumor_counts.get((chrom_key(chrom), pos))
        if not enough_depth(t, args):
            continue
        normal_out.write(chrom, pos, *counts)
        tumor_out.write(chrom, pos, *t)
    normal_out.close()
    tumor_out.close()
    write_somatic(args, args.tumor_out, exclude={(chrom_key(c), p) for c, p, _, _, _ in sites})
    if sites and tumor_out.n < 0.5 * len(sites):
        log("WARNING: only %d of %d heterozygous normal SNVs have tumor counts. A somatic-only VCF "
            "(Mutect2 without --genotype-germline-sites, Strelka2) leaves out germline sites; use "
            "--tumor-bam or a VCF that genotypes the normal's sites." % (tumor_out.n, len(sites)))


def run_tumor_only(args) -> None:
    if not args.tumor_vcf and not args.tumor_bam:
        die("tumor-only mode needs --tumor-vcf or --tumor-bam")
    panel = read_panel(args.panel)
    if args.bed:
        targets = TargetRegions(args.bed, args.padding)
        panel = [site for site in panel if targets.contains(site[0], site[1])]
    log("%s: %d panel SNVs%s" % (args.panel, len(panel), " in the targets" if args.bed else ""))
    if args.tumor_bam:
        counter = BamCounter(args.tumor_bam, args.reference, args.min_mapq, args.min_baseq)
        counts = counter.count(panel)
    else:
        wanted = {(chrom_key(c), p): (r, a) for c, p, r, a in panel}
        counts, _ = read_counts_from_vcf(args.tumor_vcf, args.tumor_sample, "tumor", args, wanted)
    writer = BafWriter(args.out, not args.no_igv, TUMOR_COLOR)
    for chrom, pos, ref, alt in panel:
        c = counts.get((chrom_key(chrom), pos))
        if enough_depth(c, args):
            writer.write(chrom, pos, *c)
    writer.close()
    write_somatic(args, args.out)
    if args.tumor_vcf and not args.tumor_bam:
        log("note: from a VCF only panel sites the caller reported are written; homozygous-reference "
            "sites are usually missing. --tumor-bam gives all covered panel sites.")


def somatic_out_path(args, tumor_out: str) -> str:
    if args.somatic_out:
        return args.somatic_out
    stem = tumor_out[:-3] if tumor_out.endswith(".gz") else tumor_out
    stem, ext = os.path.splitext(stem)
    return stem + "_somatic" + (ext or ".tsv") + (".gz" if tumor_out.endswith(".gz") else "")


def write_somatic(args, tumor_out: str, exclude=None) -> None:
    """Somatic SNVs of the tumor -> <tumor>_somatic.tsv (used by ClinCNV only for the WGD score)."""
    if not args.somatic_vcf:
        return
    reader = VcfReader(args.somatic_vcf)
    idx = reader.sample_index(args.somatic_sample or args.tumor_sample, "tumor")
    single = len(reader.samples) == 1
    opts = count_options(args)
    exclude = exclude or set()
    sites, skipped_filter, skipped_germline = [], 0, 0
    for rec in reader:
        alt = rec.biallelic_snv()
        if not alt:
            continue
        if not args.somatic_keep_filtered and not rec.passed():
            skipped_filter += 1
            continue
        key = (chrom_key(rec.chrom), rec.pos)
        if key in exclude:
            skipped_germline += 1
            continue
        sites.append((rec.chrom, rec.pos, rec.ref, alt, allele_counts(rec, rec.sample(idx), alt, single, opts)))
    log("%s: %d somatic SNVs (%d not PASS, %d at heterozygous germline sites skipped)" %
        (args.somatic_vcf, len(sites), skipped_filter, skipped_germline))
    if args.tumor_bam:
        counter = BamCounter(args.tumor_bam, args.reference, args.min_mapq, args.min_baseq)
        bam_counts = counter.count([(c, p, r, a) for c, p, r, a, _ in sites])
        sites = [(c, p, r, a, bam_counts.get((chrom_key(c), p))) for c, p, r, a, _ in sites]
    writer = BafWriter(somatic_out_path(args, tumor_out), False, TUMOR_COLOR)
    for chrom, pos, ref, alt, counts in sites:
        if enough_depth(counts, args) and counts[1] > 0:
            writer.write(chrom, pos, *counts)
    writer.close()


class TargetRegions:
    def __init__(self, path: str, padding: int):
        regions: Dict[str, List[Tuple[int, int]]] = {}
        with open_text(path) as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                f = line.split("\t")
                regions.setdefault(chrom_key(f[0]), []).append((int(f[1]) - padding, int(f[2]) + padding))
        self.starts, self.ends = {}, {}
        for key, intervals in regions.items():
            intervals.sort()
            merged = []
            for s, e in intervals:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.starts[key] = [m[0] for m in merged]
            self.ends[key] = [m[1] for m in merged]

    def contains(self, chrom: str, pos: int) -> bool:
        key = chrom_key(chrom)
        starts = self.starts.get(key)
        if not starts:
            return False
        i = bisect.bisect_right(starts, pos - 1) - 1  # BED start is 0-based
        return i >= 0 and pos <= self.ends[key][i]


def info_value(info: str, key: str) -> Optional[str]:
    """Value of one INFO key without parsing the whole (often long) INFO column."""
    start = 0
    needle = key + "="
    while True:
        i = info.find(needle, start)
        if i < 0:
            return None
        if i == 0 or info[i - 1] == ";":
            j = info.find(";", i)
            return info[i + len(needle):] if j < 0 else info[i + len(needle):j]
        start = i + 1


def run_build_panel(args) -> None:
    targets = TargetRegions(args.bed, args.padding) if args.bed else None
    reader = VcfReader(args.vcf)
    out = open_output(args.out)
    out.write("#chr\tpos\tref\talt\taf\n")
    n_written = 0
    pending = None  # line held back until we know the next SNV is not at the same position
    last_position = None
    caf = args.af_field == "CAF"
    for line in reader.raw_lines():
        fields = line.split("\t", 8)
        if len(fields) < 8:
            continue
        ref, alt = fields[3], fields[4]
        if len(ref) != 1 or (len(alt) != 1 and any(len(a) != 1 for a in alt.split(","))):
            continue  # indels; an indel at the same position does not make an SNV ambiguous
        position = (fields[0], fields[1])
        if position == last_position:  # multi-allelic site split over several lines: drop it
            pending = None
            continue
        last_position = position
        if pending is not None:
            out.write(pending)
            n_written += 1
            pending = None
        if len(alt) != 1:
            continue  # multi-allelic site on one line
        ref, alt = ref.upper(), alt.upper()
        if ref not in BASES or alt not in BASES:
            continue
        if not args.keep_filtered and fields[6] not in ("PASS", "."):
            continue
        value = info_value(fields[7], args.af_field)
        if value is None:
            continue
        try:
            af = float(value.split(",")[1]) if caf else float(value)
        except (ValueError, IndexError):
            continue
        if af < args.min_af or af > args.max_af:
            continue
        if not args.all_contigs and chrom_key(fields[0]) not in PRIMARY_CHROMOSOMES:
            continue  # chrM tells nothing about allele balance; alt/random contigs are not in target BEDs
        pos = int(fields[1])
        if targets is not None and not targets.contains(fields[0], pos):
            continue
        pending = "%s\t%d\t%s\t%s\t%.6g\n" % (chrom_out(fields[0]), pos, ref, alt, af)
    if pending is not None:
        out.write(pending)
        n_written += 1
    out.close()
    log("%s: %d common SNVs (%s in [%g, %g])" % (args.out, n_written, args.af_field, args.min_af, args.max_af))


# -------------------------------------------------------------------- CLI ----

def add_count_options(p) -> None:
    g = p.add_argument_group("allele counts (default: found automatically)")
    g.add_argument("--ref-count-field", help="FORMAT/INFO field with reference read counts")
    g.add_argument("--alt-count-field", help="FORMAT/INFO field with alternative read counts")
    g.add_argument("--vaf-field", help="FORMAT/INFO field with the alternative allele fraction")
    g.add_argument("--depth-field", help="FORMAT/INFO field with the read depth (with --vaf-field)")


def add_filter_options(p, qual=True) -> None:
    g = p.add_argument_group("filters")
    if qual:
        g.add_argument("--min-qual", type=float, default=20.0,
                       help="minimum QUAL of the variants that define the sites [20]")
        g.add_argument("--pass-only", action="store_true", help="only variants with FILTER PASS")
        g.add_argument("--het-min", type=float, default=0.1,
                       help="without a GT field, a site is heterozygous if its VAF is in [het-min, het-max] [0.1]")
        g.add_argument("--het-max", type=float, default=0.9, help="[0.9]")
    g.add_argument("--min-depth", type=int, default=10, help="minimum read depth in every written sample [10]")
    g.add_argument("--no-igv", action="store_true", help="do not write IGV tracks")


def add_somatic_options(p) -> None:
    g = p.add_argument_group("somatic SNVs (for ClinCNV's whole genome duplication score only)")
    g.add_argument("--somatic-vcf", help="somatic SNV calls of the tumor (Mutect2, Strelka2, ...)")
    g.add_argument("--somatic-sample", help="tumor column of the somatic VCF (default: --tumor-sample, "
                   "##tumor_sample, a column called TUMOR, or the only one)")
    g.add_argument("--somatic-out", help="output (default: <tumor out>_somatic.tsv)")
    g.add_argument("--somatic-keep-filtered", action="store_true", help="also somatic SNVs that did not PASS")


def add_bam_options(p) -> None:
    g = p.add_argument_group("BAM/CRAM counting (needs pysam)")
    g.add_argument("--reference", help="reference FASTA, for CRAM")
    g.add_argument("--min-mapq", type=int, default=20, help="minimum mapping quality [20]")
    g.add_argument("--min-baseq", type=int, default=20, help="minimum base quality [20]")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)

    p = sub.add_parser("vcf", help="BAF of one sample from its VCF")
    p.add_argument("--vcf", required=True)
    p.add_argument("--out", required=True, help="output <sample>.tsv")
    p.add_argument("--sample", help="sample column (default: the only/NORMAL one)")
    p.add_argument("--all-genotypes", action="store_true", help="write all SNVs, not only heterozygous ones")
    add_count_options(p)
    add_filter_options(p)
    p.set_defaults(func=run_vcf)

    p = sub.add_parser("pair", help="tumor-normal: BAF of both at the normal's heterozygous SNVs")
    p.add_argument("--normal-vcf", required=True, help="germline VCF of the normal (may be a multi-sample VCF)")
    p.add_argument("--tumor-vcf", help="VCF with tumor counts at the normal's sites (may be the same file)")
    p.add_argument("--tumor-bam", help="tumor BAM/CRAM, counted at the normal's sites (recommended)")
    p.add_argument("--normal-bam", help="count the normal from its BAM/CRAM instead of the VCF")
    p.add_argument("--normal-sample", help="normal sample column")
    p.add_argument("--tumor-sample", help="tumor sample column")
    p.add_argument("--normal-out", required=True, help="output <normal>.tsv")
    p.add_argument("--tumor-out", required=True, help="output <tumor>.tsv")
    add_count_options(p)
    add_filter_options(p)
    add_bam_options(p)
    add_somatic_options(p)
    p.set_defaults(func=run_pair)

    p = sub.add_parser("tumor-only", help="BAF of a tumor at the SNVs of a common-SNP panel")
    p.add_argument("--panel", required=True, help="panel from build-panel (TSV) or any sites VCF")
    p.add_argument("--tumor-bam", help="tumor BAM/CRAM (recommended)")
    p.add_argument("--tumor-vcf", help="tumor VCF (only reported sites can be written)")
    p.add_argument("--tumor-sample", help="tumor sample column")
    p.add_argument("--out", required=True, help="output <tumor>.tsv")
    p.add_argument("--bed", help="use only panel SNVs in these target regions")
    p.add_argument("--padding", type=int, default=100, help="padding around BED regions [100]")
    add_count_options(p)
    add_filter_options(p, qual=False)
    add_bam_options(p)
    add_somatic_options(p)
    p.set_defaults(func=run_tumor_only)

    p = sub.add_parser("build-panel", help="panel of common biallelic SNVs from a population sites VCF")
    p.add_argument("--vcf", required=True, help="e.g. af-only-gnomad.hg38.vcf.gz, 1000 Genomes sites, dbSNP; - for stdin")
    p.add_argument("--out", required=True, help="output TSV (.gz to compress)")
    p.add_argument("--min-af", type=float, default=0.01, help="minimum population AF [0.01]")
    p.add_argument("--max-af", type=float, default=1.0, help="maximum population AF [1]")
    p.add_argument("--af-field", default="AF", help="INFO field with the population AF; CAF for dbSNP [AF]")
    p.add_argument("--bed", help="keep only SNVs in these target regions")
    p.add_argument("--padding", type=int, default=100, help="padding around BED regions [100]")
    p.add_argument("--keep-filtered", action="store_true", help="keep variants that did not PASS")
    p.add_argument("--all-contigs", action="store_true",
                   help="keep chrM and alt/random/unplaced contigs (default: chr1-22, X, Y)")
    p.set_defaults(func=run_build_panel)
    return parser


def legacy_argv(argv: List[str]) -> List[str]:
    """1.x call: baf_extractor.py input.vcf output.tsv minQual"""
    if len(argv) == 3 and argv[0] not in ("vcf", "pair", "tumor-only", "build-panel") and not argv[0].startswith("-"):
        log("1.x call: running 'vcf --vcf %s --out %s --min-qual %s'" % tuple(argv))
        return ["vcf", "--vcf", argv[0], "--out", argv[1], "--min-qual", argv[2]]
    return argv


def main(argv: Optional[List[str]] = None) -> None:
    argv = legacy_argv(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
