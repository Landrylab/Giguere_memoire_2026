# Giguere_memoire_2026/04_machine_learning
This directory contains the scripts and input data required to run the machine learning analyses.

## Scripts

`01_organise_data.ipynb`: Using the input data, this script prepares dataframes with training features and labels for homolog protein and drug combinations with more than 200 data points in the FungAMR database.

`02_model_comparison.ipynb`: This script performs Train/test split + model training + model performance + plotting of recall scores, balanced accuracy scores, ROCAUC scores, confusion matrices and feature importances.

## Input data

`aminoAcidProperties.tsv` : [Expasy Protscale](https://web.expasy.org/protscale/
) data on amino acid residue properties.

`FungAMR_070425.csv` : [FungAMR database](https://doi.org/10.1038/s41564-025-02084-7) data from 2025-04-07. 

`master_positions_df_070425` : Alignment of ortholog proteins enables comparion of mutations at homologous positions. [Reference](https://doi.org/10.1038/s41564-025-02084-7).

`gemme_scores.csv.gz` : Gemme scores computed for the mutations in the FungAMR database. [Reference](https://doi.org/10.1038/s41564-025-02084-7).

`mutatex_results.csv.gz` : MutateX results computed for the mutations in the FungAMR database. [Reference](https://doi.org/10.1038/s41564-025-02084-7).

`gene_names-w-orthologs-w-newITS_2026-10-08.csv` : Dataframe of Gene name, Gene_ID, Species, Homolog family of genes included in this study.
