import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl

input_file = snakemake.input[0]


def load_df(file_path):
    import pandas as pd
    df = pd.read_csv(file_path, sep='\t', names=['Species', 'start', 'end', 'Gene_ID', 'x', 'read_depth'])
    return df


def merge_dfs(df1, df2):
    return df1.merge(df2, how='left', on=['Species', 'Gene_ID'])


def get_data(df, col_of_interest):
    dictionary = {}
    for uniq_gene in list_uniq_gene_names:
        list_cov_vals = []
        for uniq_species in list_uniq_species:
            val = df.loc[(df['Species'] == uniq_species) & (df['Homolog'] == uniq_gene), col_of_interest]
            if val.empty:
                list_cov_vals.append(-1)  # appending None causes problems
            else:
                list_cov_vals.append(np.log2(val.values[0] + 1))
        dictionary[uniq_gene] = list_cov_vals
    return dictionary


def get_mask(df, col_of_interest):
    dictionary = {}
    for uniq_gene in list_uniq_gene_names:
        list_cov_vals = []
        for uniq_species in list_uniq_species:
            val = df.loc[(df['Species'] == uniq_species) & (df['Homolog'] == uniq_gene), col_of_interest]
            if val.empty:
                list_cov_vals.append(True)
            else:
                list_cov_vals.append(False)
        dictionary[uniq_gene] = list_cov_vals
    return dictionary


def get_sample_name(file_path):
    import re
    x = re.sub(".*/", "", file_path)
    x = re.sub("_.genes_cov.tsv", "", x)
    return x


# Reorder for a specific custom sequence
order_by_activity_list = ['ITS1', 'ITS2', 'CaM', 'TUB2', 
                          'CAP1', 'PDR1', 'FCR1', 'FLO8', 'HAP5', 'MRR1', 'MRR2', 'MRR2_B', 'NRG1', 'TAC1', 'UPC2',
                          'CDR1', 'CDR2', 'MDR1', 'MDR1_B', 'CNAG_04784', 'Yor1',
                          'ERG1', 'ERG2', 'ERG2_B', 'ERG3', 'ERG3_B', 'ERG4', 'ERG4_B', 'ERG6', 'ERG10', 'CYP51', 'CYP51_B', 'ERG12', 'HMG1', 'NCP1',
                          'FCY1', 'FCY2', 'FCY2_B', 'FUR1', 'UXS1p', 'URA6', 'FKS1', 'FKS2', 'ADE17', 'ASE1', 'BCK1', 'CIS2', 'COX10', 'DPB2',
                          'MEC3', 'MSH2', 'PEA2', 'PEX17', 'REC114', 'SET2', 'SET4', 'SUI2', 'SHA3', 'TRP1', 'TRP1_B', 'SDH2', 'AlgA', 'CrcB',
                          'RPL9_A', 'RPL9_B', 'Tcb', 'Tcb_B', 'RTA2', 'RTA3', 'Dnf1', 'Dnf2', 'Nab6', 'Mrpl11', 'CAGL0E06182g', 'Gph1', 'Fps1', 'Fps2',
                          'Dot6', 'Cue3', 'Cdc6', 'CAGL0G05522g', 'CYB5', 'BOH78_2712', 'B9J08_003245', 'CAGL0M09999g', 'CPAR2_105880', 'UPS2', 'CPAR2_301760', 'B9J08_000270']


df_names = pd.read_csv("gene_names-w-orthologs-w-newITS_2026-10-08.csv")
df_names["Species"] = df_names["Species"].str.replace(" ", "_", regex=True)
df_names["Gene_ID"] = df_names["Gene_ID"].str.replace("[ \t\n]", "", regex=True)

list_uniq_gene_names = df_names['Homolog'].unique().tolist()

human_genes = ["transmembrane_protein_42",
               "granzyme_M",
               "translocon-associated_protein_subunit_beta",
               "small_GTPase",
               "Beta-defensin_1",
               "ethanolamine_kinase_2_isoform 2",
               "SH3_and_cysteine-rich_domain-containing_protein",
               "protein_phosphatase_1M",
               "IFNA14"]
list_uniq_gene_names.extend(human_genes)

list_uniq_species = df_names['Species'].unique().tolist()
list_uniq_species.append("Homo_sapiens")



# generate heatmaps.
df = load_df(input_file)

# cutting flanking regions for certain ITS1 and ITS2 regions
# flanking of 135, to really remove signal from reads overlapping flanking and ITS sequence. 
ITS_inclusion = ['CR_08780W_A', 'CAGL0L13392r', 'B9J08_001055.75', 'CPAR2_701565', 'CR_08800W_A', 'CAGL0L13376r', 'B9J08_001055.25', 'CPAR2_701550']
position_condition = ((df['x'] > 135) & (df['x'] < (df['end'] - df['start'] - 135)))

remove_mask = (
df['Gene_ID'].isin(ITS_inclusion) &
~position_condition
)

#The rows are removed only if all are true:
#Gene_ID is ITS1 or ITS2.
#The row fails the position_condition.
df = df[~remove_mask]

df_merged = merge_dfs(df, df_names)
df_merged['Homolog'] = df_merged['Homolog'].fillna(df_merged['Gene_ID'])
df_merged.drop(columns=['start', 'end', 'Gene name', 'x'], inplace=True)
df_grouped = df_merged.groupby(['Species', 'Gene_ID', 'Homolog'], as_index=False, sort=False).mean()

df_depth_heatmap = pd.DataFrame(data=get_data(df_grouped, 'read_depth'), index=list_uniq_species, columns=list_uniq_gene_names)
df_mask_heatmap = pd.DataFrame(data=get_mask(df_grouped, 'read_depth'), index=list_uniq_species, columns=list_uniq_gene_names)

## seperate dataframe into the three sections. markers, res genes, human genes
# get only markers
#markers_list = ['ITS1', 'ITS2', 'CaM', 'TUB2']
fungal_species_list = [item for item in list_uniq_species if item not in ['Homo_sapiens']]
#df_depth_markers = df_depth_heatmap.loc[fungal_species_list, markers_list]
#df_mask_markers = df_mask_heatmap.loc[fungal_species_list, markers_list]

# get only human genes
df_depth_human = df_depth_heatmap.loc[['Homo_sapiens'], human_genes]
df_mask_human = df_mask_heatmap.loc[['Homo_sapiens'], human_genes]

# get transcription factors dfs
#transcriptFactor_list = ['CAP1', 'PDR1', 'FCR1', 'FLO8', 'HAP5', 'MRR1', 'MRR2', 'NRG1', 'TAC1', 'UPC2']
#df_depth_TF = df_depth_heatmap.loc[fungal_species_list, transcriptFactor_list]
#df_mask_TF = df_mask_heatmap.loc[fungal_species_list, transcriptFactor_list]

# Erg dfs
#Erg_list = ['ERG1', 'ERG2', 'ERG2_B', 'ERG3', 'ERG3_B', 'ERG4', 'ERG4_B', 'ERG6', 'ERG10', 'CYP51', 'CYP51_B', 'ERG12', 'HMG1', 'NCP1']
#df_depth_erg = df_depth_heatmap.loc[fungal_species_list, Erg_list]
#df_mask_erg = df_mask_heatmap.loc[fungal_species_list, Erg_list]

# the rest. get only res genes from fungal species
list_res_genes = [item for item in list_uniq_gene_names if item not in human_genes]
df_depth_res = df_depth_heatmap.loc[fungal_species_list, list_res_genes]
df_mask_res = df_mask_heatmap.loc[fungal_species_list, list_res_genes]

# make all subplot heatmaps
# put heatmaps together in multi-panel figure.
#fig, axes = plt.subplots(nrows=3, ncols=3, layout="constrained", figsize=(11,10))

fig = plt.figure(figsize=(24, 12))

# GridSpec: 2 rows, 3 columns
gs = fig.add_gridspec(
    2, 3,
    height_ratios=[1, 1],
    width_ratios=[1, 1, 1]
)
#ax1 = fig.add_subplot(gs[0, 0])
ax1 = fig.add_subplot(gs[0, :])
ax2 = fig.add_subplot(gs[1, 0])
#ax4 = fig.add_subplot(gs[0, 2])

custom_cmap = mpl.colormaps.get_cmap('viridis')  # Choose your desired colormap
custom_cmap.set_bad("gainsboro")  # Set the color for masked values (e.g., "gray")

#sns.heatmap(df_depth_markers.sort_index(), vmax=5, vmin=0, ax=ax1, cbar_kws={'shrink': 0.4, 'label': 'log2 mean read depth'}, cmap=custom_cmap, square=True, mask=df_mask_markers.sort_index(), yticklabels=True)
sns.heatmap(df_depth_res[order_by_activity_list].sort_index(), vmax=5, vmin=0, ax=ax1, cbar_kws={'shrink': 0.4, 'label': 'log2 mean read depth'}, cmap=custom_cmap, square=True, mask=df_mask_res[order_by_activity_list].sort_index(), yticklabels=True)
sns.heatmap(df_depth_human.sort_index(), vmax=5, vmin=0, ax=ax2, cbar_kws={'shrink': 0.4, 'label': 'log2 mean read depth'}, cmap=custom_cmap, square=True, mask=df_mask_human.sort_index(), yticklabels=True)
#sns.heatmap(df_depth_erg.sort_index(), vmax=5, vmin=0, ax=ax4, cbar_kws={'shrink': 0.4, 'label': 'log2 mean read depth'}, cmap=custom_cmap, square=True, mask=df_mask_erg.sort_index(), yticklabels=True)

for axe in [ax1, ax2]:
    axe.xaxis.tick_top()
    axe.tick_params(axis='x', labelrotation=90)
    
#ax1.tick_params(axis='y', labelrotation=0)
ax2.tick_params(axis='y', labelrotation=0)

#sample = re.sub("_.*", "", Path(file).stem)
sample = get_sample_name(input_file)

plt.suptitle(f'read depth sample {sample}')
plt.tight_layout()
plt.savefig(f"gene_heatmaps/read_depth_{sample}_.png", dpi=300)
plt.close()



