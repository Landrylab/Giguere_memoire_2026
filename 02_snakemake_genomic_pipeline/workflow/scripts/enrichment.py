import json
import pandas as pd


data_files = snakemake.input.data_files
species_file = snakemake.input.species_file
output_file = snakemake.output[0]


def load_df(file_path):
    import pandas as pd
    df = pd.read_csv(file_path, sep='\t', names=['Species',	'startpos',	'endpos', 'numreads', 'covbases', 'coverage', 'meandepth', 'meanbaseq', 'meanmapq'])
    return df


def get_sample_name(file_path):
    import re
    x = re.sub(".*/", "", file_path)
    x = re.sub("_.regions_cov.tsv", "", x)
    return x


def remove_spaces(x):
    import re
    return re.sub(" " , "_", x)


### Main

species_identified_dict = json.load(open(species_file))
# Condition: remove keys where no species where identified
species_identified_dict = {key: value for key, value in species_identified_dict.items() if value != 'None'}
# Remove spaces in species name
species_identified_dict = {key: list(map(remove_spaces, value_list)) for key, value_list in species_identified_dict.items()}

output = 'Sample\tSpecies_identified\tfungal_num_reads\thuman_num_reads\tratio\n'

for data_file in data_files:
    sample_name = get_sample_name(data_file)
    if sample_name in species_identified_dict.keys():    
        df = load_df(data_file)
        
        denominator = int(df.loc[df['Species'] == 'Homo_sapiens', 'numreads'].iloc[0])
        if denominator == 0:
            denominator = 0.001  # prevents division by zero.

        for species in species_identified_dict[sample_name]:
            numerator = int(df.loc[df['Species'] == species, 'numreads'].iloc[0])
            ratio = numerator / denominator
            output += f'{sample_name}\t{species}\t{numerator}\t{denominator}\t{ratio}\n'
    
with open(output_file, "w") as file:
    file.write(output)