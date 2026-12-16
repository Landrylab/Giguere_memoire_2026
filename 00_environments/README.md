# Giguere_memoire_2026/00_environments
This repository contains the virtual environments required to perform the analyses described in Mathieu Giguere's mémoire.


### Folders `01_building_synthetic_genome`, `03_read_depth_analyses` and `04_machine_learning` require the `jupyter_environment.yaml` conda env.
To create it, run this command:
```
conda create --file jupyter_environment.yaml
```

To load it, run this command:
```
conda activate basicJupyter
```


### Folder `02_snakemake_genomic_pipeline` requires the `snakemake_environment.yaml` conda env.
To create it run this command:
```
conda create --file snakemake_environment.yaml
```

To load it, run this command:
```
conda activate snakemake
```