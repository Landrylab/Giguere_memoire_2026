#!/bin/bash

#SBATCH -D /home/magig218/FungAMRseer_genomic_pipeline
#SBATCH -J FungAMRseer
#SBATCH -o /home/magig218/FungAMRseer_genomic_pipeline/job_outputs/output_%j.out
#SBATCH -c 6
#SBATCH -p small
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mathieu.giguere.11@ulaval.ca
#SBATCH --time=0-23:00:00
#SBATCH --mem=10240

# Load the software with module if applicable:
#conda activate snakemake
module load bwa-mem2/2.2.1 samtools/1.21 fastqc/0.12.1 bcftools/1.15 python/3.12 bedtools/2.31.1

# Type your command line here
snakemake --jobs 6 --use-conda --conda-frontend conda --rerun-incomplete #-F
