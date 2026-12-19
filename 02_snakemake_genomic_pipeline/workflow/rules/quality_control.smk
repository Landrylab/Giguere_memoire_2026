configfile: "config/config.yml"


# =================================================================================================
#     Generate QC Stats Using FastQC on Raw Reads
# =================================================================================================


rule fastqc:
    input:
        "samples/{sample}{read}.fastq.gz",
    output:
        "quality/{sample}{read}_fastqc.html",
    log:
        "logs/fastqc/{sample}{read}.log",
    conda:
        "../envs/qc_env.yml"
    shell:
        "fastqc {input} -o quality/"


# =================================================================================================
#     Generate MultiQC report
# =================================================================================================


rule multiqc_file:
    input:
        expand(
            "quality/{sample}{read}_fastqc.html",
            sample=config["samples"],
            read=config["reads"],
        ),
    output:
        "quality/multiqc_report.html",
        "quality/multiqc_data.zip",
    log:
        "logs/multiqc.log",
    wrapper:
        "v7.1.0/bio/multiqc"
