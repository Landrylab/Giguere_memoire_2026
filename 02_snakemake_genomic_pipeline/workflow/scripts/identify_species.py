## From FungAMRseer/genomic_pipeline/v2_Identify_species.ipynb
import pandas as pd
input_files = snakemake.input
output_file = snakemake.output[0]


def initialise_df():
    df_interest = pd.DataFrame()
    df_interest['Species'] = ['Aspergillus fumigatus', 'Candida albicans', 'Candida parapsilosis', 'Candida tropicalis', 'Candidozyma auris', 'Cryptococcus neoformans', 'Nakaseomyces glabratus', 'Pichia kudriavzevii', 'Homo sapiens']
    return df_interest


def get_sample_name(file_path):
    import re
    x = re.sub(".*/", "", file_path)
    x = re.sub("_.regions_cov.tsv", "", x)
    return x


def remove_(x):
    import re
    return re.sub("_" , " ", x)


def add_interest_cols_to_df(sample_list, df_interest, interest):
    max_covs_df = pd.read_csv("synthGenome_region-lens_and_max-covs-20260710.csv", usecols=['Species', 'maximum_coverage'])

    df_interest = df_interest.merge(max_covs_df, how='left', on='Species')
    
    for i, sample in enumerate(sample_list):
        sample_name = get_sample_name(sample)
        df_sample = pd.read_csv(sample, sep='\t')
        df_sample.rename(columns={'#rname': 'Species', interest: sample_name}, inplace=True)
        df_sample = df_sample[['Species', sample_name]]
        df_sample['Species'] = df_sample['Species'].map(remove_)

        df_interest = df_interest.merge(df_sample, how='left', on='Species')
        df_interest[sample_name] = df_interest[sample_name] / df_interest['maximum_coverage'] * 100  # normalise

    df_interest.drop('maximum_coverage', axis=1, inplace=True)

    return df_interest


def identify_species(dataframe, output_filename):
    import json
    
    identification_dict = {}
    
    for col in dataframe:
        if col != 'Species':
            species_identified = (dataframe.loc[dataframe[col] >= 50, 'Species']).tolist()  # Here is an arbitrary threshold.
            if len(species_identified) == 0:
                species_identified = "None"
            
            identification_dict[col] = species_identified

    json.dump(identification_dict, open(output_filename,'w'))

def drop_samples(df, list_cols_to_keep):
    df_filtered = df[list_cols_to_keep]
    return df_filtered

def drop_species(df, list_species_to_keep):
    filtered_df = df[df['Species'].isin(list_species_to_keep)]
    return filtered_df

def make_bar_plot(df, form):
    import matplotlib.pyplot as plt
    plt.style.use('fast')
    
    SMALL_SIZE = 12
    MEDIUM_SIZE = 14
    BIGGER_SIZE = 16
    
    plt.rc('font', size=SMALL_SIZE)          # controls default text sizes
    plt.rc('axes', titlesize=SMALL_SIZE)     # fontsize of the axes title
    plt.rc('axes', labelsize=MEDIUM_SIZE)    # fontsize of the x and y labels
    plt.rc('xtick', labelsize=SMALL_SIZE)    # fontsize of the tick labels
    plt.rc('ytick', labelsize=SMALL_SIZE)    # fontsize of the tick labels
    plt.rc('legend', fontsize=SMALL_SIZE)    # legend fontsize
    plt.rc('figure', titlesize=MEDIUM_SIZE)  # fontsize of the figure title

    df.plot.bar(x='Species', figsize=(10,7),
                ylabel=f'Coverage (%)', xlabel='')

    plt.ylim(0,100)
    plt.xticks(rotation=45, ha='right')
    #plt.legend(loc='upper right')
    plt.legend(bbox_to_anchor=(1.2, 1), loc='upper right')
    #plt.tight_layout()
    plt.savefig(f'cov_files/coverage.{form}', format=form, bbox_inches='tight')
    plt.close()

#######################################################################################################################

df = add_interest_cols_to_df(input_files, initialise_df(), 'coverage')

identify_species(df, output_file)
make_bar_plot(df, 'png')