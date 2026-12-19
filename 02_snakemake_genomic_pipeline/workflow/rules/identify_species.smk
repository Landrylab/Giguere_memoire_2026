configfile: "config/config.yml"


# =================================================================================================
#     rule to identify the species present in one or more samples
# =================================================================================================


rule identification_species:
    input:
        expand("cov_files/{sample}.regions_cov.tsv", sample=config["samples"]),
    output:
        "species_identified.txt",
    log:
        "logs/id_species/id_species.log",
    conda:
        "../envs/id_species_env.yml"
    script:
        "../scripts/identify_species.py"


# =================================================================================================
#     rule to visualize the median read depth for each gene in the synthetic genome
# =================================================================================================


rule make_heatmap_plot:
    input:
        "cov_by_gene/{sample}.genes_cov.tsv",
    output:
        "gene_heatmaps/read_depth_{sample}.png",
    log:
        "logs/gene_heatmaps/gene_heatmaps_{sample}.log",
    conda:
        "../envs/id_species_env.yml"
    script:
        "../scripts/make_gene_heatmaps.py"


# =================================================================================================
#     rule to visualize the read depth of each gene-region in the synthetic genome
# =================================================================================================


rule make_metagene_plots:
    input:
        "cov_by_gene/{sample}.genes_cov.tsv",
    output:
        "metagene_plots/{sample}/completed.txt",
    log:
        "logs/metagenes/{sample}.log",
    conda:
        "../envs/id_species_env.yml"
    script:
        "../scripts/make_metagene_plots.py"