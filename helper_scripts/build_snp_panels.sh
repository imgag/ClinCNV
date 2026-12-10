#!/usr/bin/env bash
# Build the common-SNP panels for tumor-only BAF files (hg19 and GRCh38) from
# GATK's af-only-gnomad sites VCFs (gnomAD v2 allele frequencies).
# The source files (3.2 GB and 14 GB) are streamed, nothing large is stored.
#
# usage: build_snp_panels.sh OUT_DIR [MIN_AF] [TARGETS_HG19.bed] [TARGETS_GRCH38.bed]
#   MIN_AF defaults to 0.01. Without BED files the panels are genome-wide
#   (~11-12 million SNVs, ~70 MB each); restrict them later with
#   `baf_extractor.py tumor-only --bed`.
# Needs curl and python3; takes ~10 minutes per build on a fast connection.
set -euo pipefail

out_dir=${1:?usage: build_snp_panels.sh OUT_DIR [MIN_AF] [TARGETS_HG19.bed] [TARGETS_GRCH38.bed]}
min_af=${2:-0.01}
bed_hg19=${3:-}
bed_hg38=${4:-}
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
bucket=https://storage.googleapis.com/gatk-best-practices
mkdir -p "$out_dir"

build() {  # url, output, bed
    local bed_args=()
    if [ -n "$3" ]; then bed_args=(--bed "$3"); fi
    curl -sSf "$1" | python3 "$script_dir/baf_extractor.py" build-panel --vcf - --min-af "$min_af" \
        "${bed_args[@]}" --out "$2"
}

build "$bucket/somatic-hg38/af-only-gnomad.hg38.vcf.gz" "$out_dir/common_snps_af${min_af}_GRCh38.tsv.gz" "$bed_hg38" &
pid_hg38=$!
build "$bucket/somatic-b37/af-only-gnomad.raw.sites.vcf" "$out_dir/common_snps_af${min_af}_hg19.tsv.gz" "$bed_hg19" &
pid_hg19=$!
status=0
wait "$pid_hg38" || { echo "GRCh38 panel failed" >&2; status=1; }
wait "$pid_hg19" || { echo "hg19 panel failed" >&2; status=1; }
exit "$status"
