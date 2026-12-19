#!/usr/bin/env bash
set -euo pipefail

exec 2> "${snakemake_log[0]}"  # send errors to log file.

mapped_bam="${snakemake_input[1]}"

mapped_reads=$(samtools view -c -F 260 "$mapped_bam")

total_reads=$(zcat ${snakemake_input[0]} | echo $((`wc -l` / 4)))

proportion=$(echo "scale=2; $mapped_reads / $total_reads * 100" | bc)

echo "total number of reads = $total_reads reads\n" > "${snakemake_output[0]}"
echo "number of mapped reads = $mapped_reads reads\n" >> "${snakemake_output[0]}"
echo "proportion of mapped reads = $proportion%" >> "${snakemake_output[0]}"