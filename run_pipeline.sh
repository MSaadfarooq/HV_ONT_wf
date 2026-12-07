# commands for tools installation & parallel

# Fast summary statistics and length/Q-score distributions
nanoq -s -i input_reads.fastq.gz
NanoPlot --fastq input_reads.fastq.gz --plots kde hex -o qc_pre/

# Keep reads with Q >= 10 and length >= 500 bp
chopper -q 10 -l 500 -t 8 < input_reads.fastq.gz | gzip > qc_reads.fq.gz

#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR="reads_dir"
REF="GRCh38.fa"
BASE_OUT="results_all"
BASE_WORK="work_all"

mkdir -p "$BASE_OUT" "$BASE_WORK"

for fq in "$INPUT_DIR"/*.fastq.gz "$INPUT_DIR"/*.fq.gz; do
  # Skip if no matching files exist
  [ -e "$fq" ] || continue

  # Extract sample name by stripping common FASTQ extensions
  fname=$(basename "$fq")
  sample="${fname%.fastq.gz}"
  sample="${sample%.fq.gz}"

  echo "=== Running wf-human-variation for: $sample ==="

  nextflow run epi2me-labs/wf-human-variation \
    -profile singularity \
    -w "${BASE_WORK}/${sample}" \
    --sample_name "$sample" \
    --fastq "$fq" \
    --ref "$REF" \
    --snp \
    --sv \
    --out_dir "${BASE_OUT}/${sample}" \
    -resume
done

# Post-Alignment & Variant QC
# 1. Alignment depth, mapping rate, and read N50
samtools flagstat results_SAMPLE01/*.bam > qc_post/flagstat.txt
samtools stats results_SAMPLE01/*.bam | grep ^SN > qc_post/stats_summary.txt

# 2. Raw VCF summary stats (SNPs, indels, multiallelics, Ts/Tv)
bcftools stats results_SAMPLE01/*wf-human-variation*.vcf.gz > qc_post/vcf_stats.txt

RAW_SNV_VCF="results_SAMPLE01/SAMPLE01.wf_snp.vcf.gz"

# Normalize indels & split multiallelic sites against the reference FASTA
bcftools norm -m -any -f GRCh38.fa "$RAW_SNV_VCF" -Ou \
  | bcftools view -i 'FILTER="PASS" && QUAL>=20 && FORMAT/DP>=10' -Oz \
  -o filtered_snv.vcf.gz

bcftools index filtered_snv.vcf.gz

RAW_SV_VCF="results_SAMPLE01/SAMPLE01.wf_sv.vcf.gz"

# Keep PASS calls with adequate support (DV = variant read support) and realistic SV sizes
bcftools view -i 'FILTER="PASS" && INFO/SUPPORT>=5 && (SVLEN>=50 || SVLEN<=-50 || SVTYPE="BND" || SVTYPE="INV")' \
  "$RAW_SV_VCF" -Oz -o filtered_sv.vcf.gz

bcftools index filtered_sv.vcf.gz

