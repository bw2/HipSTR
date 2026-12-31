#!/bin/bash
# Runs in the Docker image, with this directory mounted. Checks that HipSTR gives the same results as the C++ program, version 0.7.
set -euo pipefail
data=$(dirname "$0")/data
output=$(mktemp -d)

HipSTR --version
if ldd "$(command -v HipSTR)" | grep "not found"; then
    echo "A shared library is missing"
    exit 1
fi

# The arguments of run_with_original_defaults in end_to_end.rs
HipSTR --bams "$data/reads.bam" --regions "$data/regions.bed" --fasta "$data/reference.fa" --str-vcf "$output/calls.vcf.gz" \
    --log "$output/log.txt" --stutter-out "$output/stutter_models.txt" --original-defaults --min-reads 10 --output-filters \
    --output-gls --output-pls
gzip -dc "$output/calls.vcf.gz" | grep -vE '^##(command|reference)=' > "$output/calls.vcf"
diff "$output/calls.vcf" "$data/v0.7/calls.vcf"
diff "$output/stutter_models.txt" "$data/v0.7/stutter_models.txt"

# With the default options, all loci are genotyped
HipSTR --bams "$data/reads.bam" --regions "$data/regions.bed" --fasta "$data/reference.fa" --str-vcf "$output/default.vcf.gz" \
    --log "$output/log.txt"
echo "$(grep -vc '^#' "$output/calls.vcf") records are the same as those of HipSTR v0.7, and" \
    "$(gzip -dc "$output/default.vcf.gz" | grep -vc '^#') loci have a record with the default options"
samtools --version | head -1
tabix --version | head -1
