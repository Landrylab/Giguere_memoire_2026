configfile: "config/config.yml"


# =================================================================================================
#     Get coverage for each species region
# =================================================================================================


rule coverage_files:
    input:
        "sorted_reads/{sample}.bam",
    output:
        "cov_files/{sample}.regions_cov.tsv",
    log:
        "logs/sam_cov/{sample}.log",
    conda:
        "../envs/samtools_env.yml"
    shell:
        "samtools coverage {input} > {output}"


# =================================================================================================
#     bedtools coverage gives us coverage and read depth by gene and flanking
# =================================================================================================


rule bedtools_coverage:
    input:
        bed="metagene-20260710.bed",
        bam="sorted_reads/{sample}.bam",
    output:
        "cov_by_gene/{sample}.genes_cov.tsv",
    log:
        "logs/bedtools_cov/{sample}.log",
    conda:
        "../envs/bedtools_env.yml"
    shell:
        "bedtools coverage -sorted -a {input.bed} -b {input.bam} -d > {output}"


# =================================================================================================
#     custom shell script to get proportion of reads that map to the synth genome.
# =================================================================================================

rule proportion_mapping:
    input:
        initial="trimmed/{sample}R1.fastq.gz",
        mapped="sorted_reads/{sample}.bam",
    output:
        "proportion_mapping/{sample}.txt",
    log:
        "logs/proportion_mapping/{sample}.log",
    conda:
        "../envs/samtools_env.yml"
    script:
        "../scripts/proportion_mapping_reads.sh"


# =================================================================================================
#     custom python script to calculate ratio of reads of identified species / reads aligned to human regions.
# =================================================================================================

rule enrichment_score:
    input:
        data_files=expand("cov_files/{sample}.regions_cov.tsv", sample=config["samples"]),
        species_file="species_identified.txt"
    output:
        "enrichment/ratios.tsv",
    log:
        "logs/enrichment/ratios.log",
    conda:
        "../envs/id_species_env.yml"
    script:
        "../scripts/enrichment.py"