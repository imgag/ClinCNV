#!/usr/bin/env python3
"""Tests for baf_extractor.py: python3 helper_scripts/test_baf_extractor.py
The BAM tests need pysam and are skipped without it."""

import gzip
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import baf_extractor as be  # noqa: E402

def vcf_text(samples, records, meta=""):
    """records: (chrom, pos, ref, alt, qual, info, format, [sample values])"""
    lines = ["##fileformat=VCFv4.2\n", meta,
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\t" + "\t".join(samples) if samples else "") + "\n"]
    for chrom, pos, ref, alt, qual, info, fmt, values in records:
        fields = [chrom, str(pos), ".", ref, alt, qual, "PASS", info]
        if samples:
            fields += [fmt] + values
        lines.append("\t".join(fields) + "\n")
    return "".join(lines)


def read_baf(path):
    with open(path) as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


class Tmp(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.d = self.dir.name

    def tearDown(self):
        self.dir.cleanup()

    def write(self, name, text, compress=False):
        path = os.path.join(self.d, name)
        with (gzip.open(path, "wt") if compress else open(path, "w")) as fh:
            fh.write(text)
        return path


class CallerFormats(Tmp):
    """One heterozygous SNV with 30 ref and 20 alt reads, written the way each caller does."""

    CASES = {
        "gatk_hc": ("GT:AD:DP:GQ:PL", "0/1:30,20:52:99:500,0,800", ""),
        "deepvariant": ("GT:GQ:DP:AD:VAF:PL", "0/1:60:50:30,20:0.4:50,0,60", ""),
        "mutect2": ("GT:AD:AF:DP:F1R2:F2R1", "0|1:30,20:0.41:50:15,10:15,10", ""),
        "freebayes": ("GT:DP:AD:RO:QR:AO:QA", "0/1:50:30,20:30:1000:20:700", ""),
        "freebayes_no_ad": ("GT:DP:RO:QR:AO:QA", "0/1:50:30:1000:20:700", ""),
        "varscan2": ("GT:GQ:SDP:DP:RD:AD:FREQ:PVAL", "0/1:99:50:50:30:20:40%:1e-10", ""),
        "strelka2_germline": ("GT:GQ:GQX:DP:DPF:AD:ADF:ADR:SB:FT:PL", "0/1:99:99:50:0:30,20:15,10:15,10:0:PASS:400,0,500", ""),
        "strelka2_somatic": ("DP:FDP:SDP:SUBDP:AU:CU:GU:TU", "50:0:0:0:30,31:0,0:20,21:0,0", ""),
        "bcftools_adf_adr": ("GT:PL:DP:ADF:ADR", "0/1:100,0,120:50:15,10:15,10", ""),
        "bcftools_dp4_info": ("GT:PL", "0/1:100,0,120", "DP=50;DP4=15,15,10,10"),
        "platypus": ("GT:GL:GOF:GQ:NR:NV", "0/1:-1,0,-1:3:99:50:20", ""),
        "freq_and_dp_only": ("GT:DP:AF", "0/1:50:0.4", ""),
        "info_ro_ao": ("GT", "0/1", "DP=50;RO=30;AO=20"),
    }

    def test_all_callers(self):
        for name, (fmt, value, info) in self.CASES.items():
            with self.subTest(caller=name):
                vcf = self.write(name + ".vcf", vcf_text(["S"], [("chr1", 1000, "A", "G", "50", info or ".", fmt, [value])]))
                out = os.path.join(self.d, name + ".tsv")
                be.main(["vcf", "--vcf", vcf, "--out", out])
                self.assertEqual(read_baf(out), [["chr1", "1000", "1000", "chr1_1000", "0.4000", "50"]])
                igv = os.path.join(self.d, name + "_baf.igv")
                with open(igv) as fh:
                    lines = fh.read().splitlines()
                self.assertEqual(lines[0], "#type=GENE_EXPRESSION")
                self.assertEqual(lines[2], "Chromosome\tStart\tEnd\tFeature\t" + name)
                self.assertEqual(lines[3], "chr1\t999\t1000\tchr1_1000\t0.4000")

    def test_strelka_uses_ref_and_alt_bases(self):
        rec = be.VcfRecord(["chr1", "5", ".", "C", "T", ".", "PASS", ".", "DP:AU:CU:GU:TU", "40:1,1:25,26:0,0:14,14"])
        self.assertEqual(be.allele_counts(rec, rec.sample(0), "T", True, be.CountOptions()), (25.0, 14.0))

    def test_gvcf_non_ref_allele(self):
        rec = be.VcfRecord(["1", "5", ".", "C", "T,<NON_REF>", "60", ".", ".", "GT:AD:DP", "0/1:10,8,0:18"])
        self.assertEqual(rec.biallelic_snv(), "T")
        self.assertEqual(be.allele_counts(rec, rec.sample(0), "T", True, be.CountOptions()), (10.0, 8.0))

    def test_user_fields(self):
        rec = be.VcfRecord(["1", "5", ".", "C", "T", "60", ".", ".", "GT:XR:XA", "0/1:12:7"])
        opts = be.CountOptions(ref_field="XR", alt_field="XA")
        self.assertEqual(be.allele_counts(rec, rec.sample(0), "T", True, opts), (12.0, 7.0))

    def test_filters(self):
        records = [
            ("chr1", 100, "A", "G", "50", ".", "GT:AD", ["0/1:10,10"]),   # kept
            ("chr1", 200, "A", "G", "50", ".", "GT:AD", ["1/1:0,20"]),    # homozygous
            ("chr1", 300, "AT", "A", "50", ".", "GT:AD", ["0/1:10,10"]),  # indel
            ("chr1", 400, "A", "G,T", "50", ".", "GT:AD", ["1/2:0,10,10"]),  # multi-allelic
            ("chr1", 500, "A", "G", "5", ".", "GT:AD", ["0/1:10,10"]),    # low QUAL
            ("chr1", 600, "A", "G", "50", ".", "GT:AD", ["0/1:3,3"]),     # low depth
            ("1", 700, "a", "c", ".", ".", "GT:AD", ["0|1:10,10"]),       # no chr prefix, QUAL '.'
        ]
        vcf = self.write("f.vcf.gz", vcf_text(["S"], records), compress=True)
        out = os.path.join(self.d, "f.tsv")
        be.main(["vcf", "--vcf", vcf, "--out", out, "--no-igv"])
        self.assertEqual([r[1] for r in read_baf(out)], ["100", "700"])
        self.assertEqual(read_baf(out)[1][0], "chr1")
        self.assertFalse(os.path.exists(os.path.join(self.d, "f_baf.igv")))

    def test_legacy_call(self):
        vcf = self.write("l.vcf", vcf_text(["S"], [("chr2", 5, "C", "T", "50", ".", "GT:AD:DP", ["0/1:5,15:20"])]))
        out = os.path.join(self.d, "l.tsv")
        be.main([vcf, out, "40"])
        self.assertEqual(read_baf(out), [["chr2", "5", "5", "chr2_5", "0.7500", "20"]])


class PairMode(Tmp):
    def test_two_vcfs(self):
        normal = self.write("n.vcf", vcf_text(["N1"], [
            ("chr1", 100, "A", "G", "50", ".", "GT:AD", ["0/1:20,20"]),
            ("chr1", 200, "C", "T", "50", ".", "GT:AD", ["0/1:22,18"]),
            ("chr1", 300, "G", "A", "50", ".", "GT:AD", ["1/1:0,40"]),
        ]))
        tumor = self.write("t.vcf", vcf_text(["T1"], [
            ("chr1", 100, "A", "G", "50", ".", "GT:RO:AO", ["0/1:10:30"]),
            ("chr1", 200, "C", "T", "50", ".", "GT:RO:AO", ["0/0:40:0"]),
            ("chr1", 300, "G", "A", "50", ".", "GT:RO:AO", ["1/1:0:40"]),
            ("chr1", 900, "G", "A", "50", ".", "GT:RO:AO", ["0/1:30:10"]),
        ]))
        n_out, t_out = os.path.join(self.d, "N1.tsv"), os.path.join(self.d, "T1.tsv")
        be.main(["pair", "--normal-vcf", normal, "--tumor-vcf", tumor, "--normal-out", n_out, "--tumor-out", t_out])
        self.assertEqual([(r[1], r[4]) for r in read_baf(n_out)], [("100", "0.5000"), ("200", "0.4500")])
        self.assertEqual([(r[1], r[4]) for r in read_baf(t_out)], [("100", "0.7500"), ("200", "0.0000")])
        self.assertTrue(os.path.exists(os.path.join(self.d, "N1_baf.igv")))
        self.assertTrue(os.path.exists(os.path.join(self.d, "T1_baf.igv")))

    def test_mutect2_multisample(self):
        meta = "##normal_sample=NORM\n##tumor_sample=TUM\n"
        vcf = self.write("m.vcf", vcf_text(["TUM", "NORM"], [
            ("chr1", 100, "A", "G", ".", ".", "GT:AD:AF:DP", ["0/1:10,30:0.75:40", "0/1:20,20:0.5:40"]),
            ("chr1", 200, "A", "G", ".", ".", "GT:AD:AF:DP", ["0/1:30,10:0.25:40", "0/0:40,0:0.0:40"]),
        ], meta))
        n_out, t_out = os.path.join(self.d, "N.tsv"), os.path.join(self.d, "T.tsv")
        be.main(["pair", "--normal-vcf", vcf, "--tumor-vcf", vcf, "--normal-out", n_out, "--tumor-out", t_out])
        self.assertEqual([(r[1], r[4]) for r in read_baf(n_out)], [("100", "0.5000")])
        self.assertEqual([(r[1], r[4]) for r in read_baf(t_out)], [("100", "0.7500")])

    def test_somatic_snvs_separate_file(self):
        normal = self.write("n.vcf", vcf_text(["N1"], [
            ("chr1", 100, "A", "G", "50", ".", "GT:AD", ["0/1:20,20"]),
            ("chr1", 200, "C", "T", "50", ".", "GT:AD", ["0/1:22,18"]),
        ]))
        tumor = self.write("t.vcf", vcf_text(["T1"], [
            ("chr1", 100, "A", "G", "50", ".", "GT:AD", ["0/1:10,30"]),
            ("chr1", 200, "C", "T", "50", ".", "GT:AD", ["0/1:20,20"]),
        ]))
        somatic_text = vcf_text(["NORM", "TUM"], [
            ("chr1", 100, "A", "G", ".", ".", "GT:AD", ["0/1:20,20", "0/1:10,30"]),  # germline het site
            ("chr1", 500, "C", "A", ".", ".", "GT:AD", ["0/0:40,0", "0/1:30,10"]),
            ("chr1", 600, "C", "A", ".", ".", "GT:AD", ["0/0:40,0", "0/1:35,5"]),     # not PASS
            ("chr2", 700, "G", "T", ".", ".", "GT:AD", ["0/0:40,0", "0/1:20,20"]),
        ], "##normal_sample=NORM\n##tumor_sample=TUM\n")
        lines = somatic_text.split("\n")
        lines = [l.replace("\tPASS\t", "\tweak_evidence\t") if l.startswith("chr1\t600") else l for l in lines]
        somatic = self.write("s.vcf", "\n".join(lines))
        n_out, t_out = os.path.join(self.d, "N1.tsv"), os.path.join(self.d, "T1.tsv")
        be.main(["pair", "--normal-vcf", normal, "--tumor-vcf", tumor, "--normal-out", n_out, "--tumor-out", t_out,
                 "--somatic-vcf", somatic])
        # the BAF file used for calling does not change
        self.assertEqual([r[1] for r in read_baf(t_out)], ["100", "200"])
        s_out = os.path.join(self.d, "T1_somatic.tsv")
        self.assertEqual([(r[0], r[1], r[4], r[5]) for r in read_baf(s_out)],
                         [("chr1", "500", "0.2500", "40"), ("chr2", "700", "0.5000", "40")])
        self.assertFalse(os.path.exists(os.path.join(self.d, "T1_somatic_baf.igv")))
        be.main(["pair", "--normal-vcf", normal, "--tumor-vcf", tumor, "--normal-out", n_out, "--tumor-out", t_out,
                 "--somatic-vcf", somatic, "--somatic-keep-filtered", "--somatic-out", os.path.join(self.d, "x.tsv")])
        self.assertEqual([r[1] for r in read_baf(os.path.join(self.d, "x.tsv"))], ["500", "600", "700"])

    def test_strelka_named_columns_and_no_gt(self):
        vcf = self.write("s.vcf", vcf_text(["NORMAL", "TUMOR"], [
            ("chr1", 100, "A", "G", ".", ".", "DP:AU:CU:GU:TU", ["40:20,20:0,0:20,20:0,0", "40:5,5:0,0:35,35:0,0"]),
            ("chr1", 200, "A", "G", ".", ".", "DP:AU:CU:GU:TU", ["40:39,39:0,0:1,1:0,0", "40:20,20:0,0:20,20:0,0"]),
        ]))
        n_out, t_out = os.path.join(self.d, "N.tsv"), os.path.join(self.d, "T.tsv")
        be.main(["pair", "--normal-vcf", vcf, "--tumor-vcf", vcf, "--normal-out", n_out, "--tumor-out", t_out])
        self.assertEqual([(r[1], r[4]) for r in read_baf(t_out)], [("100", "0.8750")])


class Panel(Tmp):
    def test_build_panel(self):
        records = [
            ("1", 100, "A", "G", ".", "AC=5;AF=0.2", None, None),
            ("1", 200, "A", "G", ".", "AF=0.001", None, None),        # rare
            ("1", 300, "A", "G", ".", "AF=0.3", None, None),          # split multi-allelic
            ("1", 300, "A", "T", ".", "AF=0.1", None, None),
            ("1", 400, "A", "G", ".", "AF=0.3", None, None),          # SNV next to an indel: kept
            ("1", 400, "AT", "A", ".", "AF=0.3", None, None),
            ("1", 500, "A", "G,C", ".", "AF=0.3,0.2", None, None),    # multi-allelic
            ("1", 5000, "A", "G", ".", "AF=0.3", None, None),         # off target
            ("1", 600, "A", "G", ".", "MLEAF=0.5;AF=0.05", None, None),
        ]
        vcf = self.write("pop.vcf", vcf_text([], records))
        bed = self.write("t.bed", "chr1\t50\t700\n")
        out = os.path.join(self.d, "panel.tsv.gz")
        be.main(["build-panel", "--vcf", vcf, "--bed", bed, "--out", out])
        with gzip.open(out, "rt") as fh:
            rows = [line.split("\t")[:2] for line in fh if not line.startswith("#")]
        self.assertEqual(rows, [["chr1", "100"], ["chr1", "400"], ["chr1", "600"]])
        self.assertEqual(len(be.read_panel(out)), 3)

    def test_tumor_only_vcf(self):
        panel = self.write("p.tsv", "#chr\tpos\tref\talt\taf\nchr1\t100\tA\tG\t0.3\nchr1\t200\tC\tT\t0.2\n")
        tumor = self.write("t.vcf", vcf_text(["T"], [
            ("chr1", 100, "A", "G", "50", ".", "GT:AD", ["0/1:10,30"]),
            ("chr1", 150, "A", "G", "50", ".", "GT:AD", ["0/1:30,10"]),  # not in the panel (somatic)
            ("chr1", 200, "C", ".", ".", ".", "GT:AD:DP", ["0/0:25:25"]),  # reference call
        ]))
        out = os.path.join(self.d, "T.tsv")
        be.main(["tumor-only", "--panel", panel, "--tumor-vcf", tumor, "--out", out])
        self.assertEqual([(r[1], r[4], r[5]) for r in read_baf(out)], [("100", "0.7500", "40"), ("200", "0.0000", "25")])
        bed = self.write("t.bed", "chr1\t150\t250\n")
        be.main(["tumor-only", "--panel", panel, "--tumor-vcf", tumor, "--out", out, "--bed", bed, "--padding", "0"])
        self.assertEqual([r[1] for r in read_baf(out)], ["200"])


try:
    import pysam
except ImportError:
    pysam = None


@unittest.skipIf(pysam is None, "pysam not installed")
class BamCounting(Tmp):
    def make_bam(self, name, sites, length=2000):
        """sites: {pos: (ref, alt, n_ref, n_alt)}; reads of 100 bp centred on each site."""
        random.seed(1)
        genome = [random.choice("ACGT") for _ in range(length)]
        for pos, (ref, _, _, _) in sites.items():
            genome[pos - 1] = ref
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": length}]}
        reads = []
        for pos, (ref, alt, n_ref, n_alt) in sites.items():
            for k in range(n_ref + n_alt):
                start = pos - 50 + (k % 20) - 10
                seq = genome[start:start + 100]
                if k >= n_ref:
                    seq[pos - 1 - start] = alt
                reads.append((start, "".join(seq)))
        reads.sort()
        path = os.path.join(self.d, name + ".bam")
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            for i, (start, seq) in enumerate(reads):
                a = pysam.AlignedSegment()
                a.query_name, a.query_sequence, a.flag = "r%d" % i, seq, 0
                a.reference_id, a.reference_start, a.mapping_quality = 0, start, 60
                a.cigar = [(0, 100)]
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)
        pysam.index(path)
        return path

    def test_pair_and_tumor_only_from_bam(self):
        bam = self.make_bam("T1", {300: ("A", "G", 10, 30), 700: ("C", "T", 40, 0), 1500: ("G", "A", 0, 25)})
        normal = self.write("n.vcf", vcf_text(["N1"], [
            ("1", 300, "A", "G", "50", ".", "GT:AD", ["0/1:20,20"]),
            ("1", 700, "C", "T", "50", ".", "GT:AD", ["0/1:20,22"]),
        ]))
        n_out, t_out = os.path.join(self.d, "N1.tsv"), os.path.join(self.d, "T1.tsv")
        be.main(["pair", "--normal-vcf", normal, "--tumor-bam", bam, "--normal-out", n_out, "--tumor-out", t_out])
        self.assertEqual([(r[1], r[4], r[5]) for r in read_baf(t_out)], [("300", "0.7500", "40"), ("700", "0.0000", "40")])

        panel = self.write("p.tsv", "chr1\t300\tA\tG\nchr1\t700\tC\tT\nchr1\t1500\tG\tA\nchr1\t1900\tA\tC\n")
        out = os.path.join(self.d, "T1_to.tsv")
        be.main(["tumor-only", "--panel", panel, "--tumor-bam", bam, "--out", out])
        self.assertEqual([(r[1], r[4]) for r in read_baf(out)], [("300", "0.7500"), ("700", "0.0000"), ("1500", "1.0000")])

        # somatic SNVs counted in the BAM (the VCF counts are ignored)
        somatic = self.write("s.vcf", vcf_text(["T1"], [("1", 1500, "G", "A", ".", ".", "GT:AD", ["0/1:5,5"])]))
        be.main(["tumor-only", "--panel", panel, "--tumor-bam", bam, "--out", out, "--somatic-vcf", somatic])
        self.assertEqual([(r[1], r[4], r[5]) for r in read_baf(os.path.join(self.d, "T1_to_somatic.tsv"))], [("1500", "1.0000", "25")])


if __name__ == "__main__":
    unittest.main()
