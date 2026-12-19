configfile: "config/config.yml"


# =================================================================================================
#     Generate .fai file of the synthetic genome
# =================================================================================================


rule samtools_faidx:
    input:
        "synthetic_genome-20260710.fa",
    output:
        "synthetic_genome-20260710.fa.fai",
    log:
        "logs/faidx/synthetic_genome.log",
    conda:
        "../envs/samtools_env.yml"
    threads: 1
    shell:
        "samtools faidx {input}"


# =================================================================================================
#     Generate the index files required for bwa_mem2
# =================================================================================================


rule bwa_mem2_index:
    input:
        "{genome}",
    output:
        "{genome}.0123",
        "{genome}.amb",
        "{genome}.ann",
        "{genome}.bwt.2bit.64",
        "{genome}.pac",
    log:
        "logs/bwa-mem2_index/{genome}.log",
    wrapper:
        "v7.0.0/bio/bwa-mem2/index"
        #"v7.2.0/bio/bwa-mem2/index"

# =================================================================================================
#     Trim the raw reads
# =================================================================================================


rule trimmomatic_pe_gz_gz:
    input:
        r1="samples/{sample}R1.fastq.gz",
        r2="samples/{sample}R2.fastq.gz",
        #r1="/project/chlandry/projects/targetedSequencing/WGS_samples/{sample}R1.fastq.gz",
        #r2="/project/chlandry/projects/targetedSequencing/WGS_samples/{sample}R2.fastq.gz",
        #r1="/project/chlandry/projects/gapp/WGS_Champignons_20Mb_700/fastq/NS.X0115.006.UDP0034_i7---UDP0034_i5.{sample}R1.fastq.gz",
        #r2="/project/chlandry/projects/gapp/WGS_Champignons_20Mb_700/fastq/NS.X0115.006.UDP0034_i7---UDP0034_i5.{sample}R2.fastq.gz",
    output:
        r1="trimmed/{sample}R1.fastq.gz",
        r2="trimmed/{sample}R2.fastq.gz",
        # reads where trimming entirely removed the mate
        r1_unpaired="trimmed/{sample}R1_unpaired.fastq.gz",
        r2_unpaired="trimmed/{sample}R2_unpaired.fastq.gz",
    log:
        "logs/trimmomatic/{sample}.log",
    params:
        # list of trimmers (see manual)
        trimmer=["TRAILING:3"],
        # optional parameters
        extra="",
        compression_level="-9",
    threads: 32
    resources:
        mem_mb=1024,
    wrapper:
        "v7.1.0/bio/trimmomatic"


# =================================================================================================
#     Align reads on synthetic genome
# =================================================================================================


rule bwa_map:
    input:
        index="synthetic_genome-20260710.fa.bwt.2bit.64",
        fa="synthetic_genome-20260710.fa",
        r1="trimmed/{sample}R1.fastq.gz",
        r2="trimmed/{sample}R2.fastq.gz",
        zero="synthetic_genome-20260710.fa.0123",
        amb="synthetic_genome-20260710.fa.amb",
        ann="synthetic_genome-20260710.fa.ann",
        bwt="synthetic_genome-20260710.fa.bwt.2bit.64",
        pac="synthetic_genome-20260710.fa.pac",
    output:
        "mapped_reads/{sample}.bam",
    log:
        "logs/bwa_mem/{sample}.log",
    conda:
        "../envs/bwa_mem2_env.yml"
    shell:
        "bwa-mem2 mem {input.fa} {input.r1} {input.r2} | samtools view -Sb -F 2048 -e '[AS]>74' > {output}"


# =================================================================================================
#     Sort reads
# =================================================================================================


rule samtools_sort:
    input:
        "mapped_reads/{sample}.bam",
    output:
        "sorted_reads/{sample}.bam",
    log:
        "logs/sam_sort/{sample}.log",
    conda:
        "../envs/samtools_env.yml"
    shell:
        "samtools sort -T sorted_reads/{wildcards.sample} "
        "-O bam {input} > {output}"


# =================================================================================================
#     Edit read groups
# =================================================================================================


rule modify_read_groups:
    input:
        "sorted_reads/{sample}.bam",
    output:
        "rg_reads/{sample}.bam",
    log:
        "logs/rg/{sample}.log",
    conda:
        "../envs/samtools_env.yml"
    shell:
        "samtools addreplacerg -r 'ID:{wildcards.sample}' -r 'LB:2209' -r 'PL:ILLUMINA' -r 'PU:testing001' -r 'SM:{wildcards.sample}' -o {output} {input}"


# =================================================================================================
#     Remove duplicates
# =================================================================================================


rule markduplicates_bam:
    input:
        bams="rg_reads/{sample}.bam",
    output:
        bam="dedup/{sample}.bam",
        metrics="dedup/{sample}.metrics.txt",
    log:
        "logs/dedup/{sample}.log",
    params:
        extra="--REMOVE_DUPLICATES true",
    resources:
        mem_mb=1024,
    wrapper:
        "v7.2.0/bio/picard/markduplicates"


# =================================================================================================
#     Get index of .bam files
# =================================================================================================


rule samtools_index_dedup:
    input:
        "dedup/{sample}.bam",
    output:
        "dedup/{sample}.bai",
    log:
        "logs/sam_index_dedup/{sample}.log",
    conda:
        "../envs/samtools_env.yml"
    shell:
        "samtools index {input} {output}"


rule samtools_index_sorted:
    input:
        "sorted_reads/{sample}.bam",
    output:
        "sorted_reads/{sample}.bai",
    log:
        "logs/sam_index_sorted/{sample}.log",
    conda:
        "../envs/samtools_env.yml"
    shell:
        "samtools index {input} {output}"


# =================================================================================================
#     variant calling on rg.sorted.bam files
# =================================================================================================


rule bcftools_call:
    input:
        fa="synthetic_genome-20260710.fa",
        fai="synthetic_genome-20260710.fa.fai",
        bam="dedup/{sample}.bam",
        bai="dedup/{sample}.bai",
    output:
        "calls/{sample}.vcf",
    log:
        "logs/bcftools/{sample}.log",
    conda:
        "../envs/bcftools_env.yml"
    shell:
        """
        bcftools mpileup -d 10000000 -f {input.fa} -a FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR -Ou {input.bam} 2> {log} | \
        bcftools call -m -A -Ov 2>> {log} | \
        bcftools view -e 'ALT="."' -o {output} 2>> {log}
        """
        #"bcftools mpileup -f {input.fa} {input.bam} -a FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR | bcftools call -Amv > {output}"


# =================================================================================================
#     get amino acid variants
# =================================================================================================

rule get_aa_variants:
    input:
        "calls/{sample}.vcf",
    output:
        "aa_variants/{sample}amino_acid_variants.csv",
    log:
        "logs/get_aa_variants/{sample}.log",
    conda:
        "../envs/id_species_env.yml"
    script:
        "../scripts/get_aa_variants.py"


rule bcftools_csq:
    input:
        vcf="calls/{sample}.vcf",
        fasta="synthetic_genome-20260710.fa",
        gff="reference_genomes_files/synthetic_files/merged_gff2gff_synth_genome.gff3",
    output:
        "csq/{sample}csq_pred.vcf",
    log:
        "logs/csq/{sample}.log",
    conda:
        "../envs/bcftools_env.yml"
    shell:
        "bcftools csq -f {input.fasta} -g {input.gff} --phase a --force {input.vcf} -o {output}"

# =================================================================================================
#     compare variants with FungAMR database
# =================================================================================================

rule compare_w_database:
    input:
        "aa_variants/{sample}amino_acid_variants.csv",
    output:
        "fungAMR_variant_reports/{sample}variant_report.html",
    log:
        "logs/compare_w_database/{sample}.log",
    conda:
        "../envs/id_species_env.yml"
    script:
        "../scripts/compare_w_database.py"