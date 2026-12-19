import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import re


samples_list = snakemake.input


def get_sample_name(file_path):
    x = re.sub(".*/", "", file_path)
    x = re.sub("_.genes_cov.tsv", "", x)
    return x


def load_df(file_path):
    import pandas as pd
    df = pd.read_csv(file_path, sep='\t', names=['Species', 'start', 'end', 'Gene_ID', 'x', 'read_depth'])
    return df


def merge_dfs(df1, df2):
    return df1.merge(df2, how='left', on=['Species', 'Gene_ID'])


def norm_x(df):
    gene_ids_list = list(df['Gene_ID'].unique())
    for gene_id in gene_ids_list:
        x_values = df[df['Gene_ID'] == gene_id]['x']
        gene_len = len(x_values)
        normed_x_values = x_values / gene_len * 100
        df.loc[df['Gene_ID'] == gene_id, 'x'] = normed_x_values


def plot_metagene(df, gene_name, output_folder_path, sample_name, color_palette):
    plt.clf() # resets figure
    
    gene_df = df[df['Gene name'] == gene_name]
    gene_df = gene_df.astype({"x": 'float64'})
    gene_df["log2_read_depth"] = np.log2(df['read_depth'] + 1)
    
    copy_df = gene_df.copy(deep=True)

    norm_x(copy_df)
    
    ax = sns.lineplot(data=copy_df, x='x', y='log2_read_depth', hue='Species', palette=color_palette)
    sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))

    ax.set_title(f'{sample_name}:{gene_name}')
    ax.set_xlabel("normalized position in gene+flanking region")
    ax.set_ylabel("log2 read depth")
    
    # add vertical lines to delimit flanking regions.
    gene_ids_list = list(gene_df['Gene_ID'].unique())
    for gene_id in gene_ids_list:
        x_values = gene_df[gene_df['Gene_ID'] == gene_id]['x']
        gene_len = len(x_values)
        if gene_id == "AFUA_4G06890":
            flanking_len = 500
        else:
            flanking_len = 100
        begin_gene_x_value = flanking_len / gene_len * 100
        end_gene_x_value = (gene_len - flanking_len) / gene_len * 100

        species = gene_df.loc[gene_df['Gene_ID'] == gene_id, 'Species'].values[0]
        ax.axvline(x=begin_gene_x_value, color=color_palette[species], linestyle=':', linewidth=1)
        ax.axvline(x=end_gene_x_value, color=color_palette[species], linestyle=':', linewidth=1)

    plt.savefig(f"{output_folder_path}{gene_name}-metagene_plot.png", bbox_inches='tight')


# ------------------------------------------------------------------------

names_df = pd.read_csv("gene_names-w-orthologs-w-newITS_2026-10-08.csv")
names_df["Species"] = names_df["Species"].str.replace(" ", "_", regex=True)
names_df["Gene_ID"] = names_df["Gene_ID"].str.replace("[ \t\n]", "", regex=True)


for j in samples_list:
    full_df = load_df(j)
    merged_df = merge_dfs(full_df, names_df)
    merged_df['Gene name'] = merged_df['Gene name'].fillna(merged_df['Gene_ID'])

    sample_name = get_sample_name(j)
    
    # set color palette
    species_list = list(merged_df['Species'].unique())
    colors = sns.color_palette("colorblind", n_colors=len(species_list))
    palette_dict = {}
    for index, sp in enumerate(species_list):
            palette_dict[sp] = colors[index]

    gene_name_list = list(merged_df['Gene name'].unique())
    for i in gene_name_list:
        plot_metagene(merged_df, i, f"metagene_plots/{sample_name}_/", sample_name, palette_dict)
    
    with open(f"metagene_plots/{sample_name}_/completed.txt", 'w') as text_file:
        pass  # No content is written, so the file remains empty