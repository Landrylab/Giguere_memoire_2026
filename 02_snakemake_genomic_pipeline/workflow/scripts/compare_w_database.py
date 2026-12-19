import pandas as pd
import re
input_file = snakemake.input[0]
output_file = snakemake.output[0]

##########################################

def rm_formatting(sp):
    return re.sub("_", " ", sp)

##########################################


def check_string_in_file(file_path, search_string):
    # Open the file in read mode ('r') with UTF-8 encoding
    with open(file_path, 'r', encoding='utf-8') as file:
        # Read the file line by line
        for line in file:
            if search_string in line:
                return True
    return False

#########################################

if check_string_in_file(input_file, "No variants in coding sequences"):
    # make .html report
    f = open(output_file, 'w')

    # the html code which will go in the file
    html_template = f"""<html>
    <head>
    <title>FungAMRseer Report of Identified Amino Acid Variants</title>
    <style>
            h1 {{
            text-align: center;
            }}
            body {{
            padding: 60px; /* Adds 60 pixels of padding on all four sides */
            }}
            table {{
                width: 60%;
                border-collapse: collapse;
                margin: 20px auto;
            }}
            th, td {{
                border: 1px solid black;
                padding: 8px;
                text-align: center;
            }}
            th {{
                background-color: #4CAF50;
                color: white;
            }}
            tr:nth-child(even) {{
                background-color: #f2f2f2;
            }}
            tr:hover {{background-color: #27BEF5;}}
        </style>
    </head>
    <body>
    <h1>FungAMRseer Report of Identified Amino Acid Variants</h1>
    <h2>No variants identified</h2>
    <p style="text-align: right;"<br>Developed by Mathieu Giguere and the LandryLab,<br>2026</p>
    </body>
    </html>
    """

    # writing the code into the file
    f.write(html_template)

    # close the file
    f.close()

else:

    # load variants
    variants_df = pd.read_csv(input_file).rename(columns={'gene_name':'gene or protein name','delta_AA':'mutation'})
    variants_df["species"] = variants_df["species"].map(rm_formatting)
    variants_cleaned_df = variants_df.map(lambda x: x.strip() if isinstance(x, str) else x)
    variants_cleaned_df['gene or protein name'] = variants_cleaned_df['gene or protein name'].str.upper()

    # load database
    database_df = pd.read_csv('FungAMR_070425.csv')
    database_cleaned_df = database_df.map(lambda x: x.strip() if isinstance(x, str) else x)
    database_cleaned_df['gene or protein name'] = database_cleaned_df['gene or protein name'].str.upper()

    # merge dataframes
    merged_df = pd.merge(variants_cleaned_df, database_cleaned_df, how='left', on=['species', 'gene or protein name', 'mutation'])
    results_df = merged_df[['species', 'gene or protein name', 'mutation', 'drug', 'Strongest resistance evidence reported', 'Strongest sensitivity evidence reported', 'pubmedid', 'ortho_mut']].drop_duplicates()

    # split known and unknown aa substitutions
    #known_df = results_df.dropna(subset=['Strongest resistance evidence reported', 'Strongest sensitivity evidence reported'], how='all').reset_index(drop=True)
    # add orthologous mutations. Select and add rows where ortho_mut matches
    only_known_df = results_df.dropna(subset=['Strongest resistance evidence reported', 'Strongest sensitivity evidence reported'], how='all').reset_index(drop=True)
    data_w_ortho_mut = database_cleaned_df[['species', 'gene or protein name', 'mutation', 'drug', 'Strongest resistance evidence reported', 'Strongest sensitivity evidence reported', 'pubmedid', 'ortho_mut']].dropna(subset=['ortho_mut']).reset_index(drop=True)
    matching_rows = data_w_ortho_mut[data_w_ortho_mut['ortho_mut'].isin(only_known_df['ortho_mut'].to_list())]

    known_df = pd.concat([only_known_df, matching_rows], ignore_index=True).drop_duplicates()
    
    #### simplify R/S scores of known_df
    #import numpy as np
    #list_scores = []
    #res_scores = known_df['Strongest resistance evidence reported'].to_list()
    #sen_scores = known_df['Strongest sensitivity evidence reported'].to_list()
    #for r, score in enumerate(res_scores):
    #    if np.isnan(score) and np.isnan(sen_scores[r]):
    #        list_scores.append(np.nan)
    #    elif (score <= abs(sen_scores[r])) or np.isnan(sen_scores[r]):
    #        list_scores.append("R")
    #    elif (score > abs(sen_scores[r])) or np.isnan(score):
    #        list_scores.append("S")
    #    else:
    #        list_scores.append(np.nan)

    #known_df['Resistance/Susceptibility'] = list_scores
    #known_df = known_df[['species', 'gene or protein name', 'mutation', 'drug', 'Resistance/Susceptibility', 'pubmedid']]
    known_df = known_df[['species', 'gene or protein name', 'mutation', 'drug', 'Strongest resistance evidence reported', 'Strongest sensitivity evidence reported', 'pubmedid']]

    unknown_df = results_df[(results_df['Strongest resistance evidence reported'].isna()) & (results_df['Strongest sensitivity evidence reported'].isna())].reset_index(drop=True)

    #### simplify R/S scores of unknown_df
    #import numpy as np
    #list_scores = []
    #res_scores = unknown_df['Strongest resistance evidence reported'].to_list()
    #sen_scores = unknown_df['Strongest sensitivity evidence reported'].to_list()
    #for r, score in enumerate(res_scores):
    #    if np.isnan(score) and np.isnan(sen_scores[r]):
    #        list_scores.append(np.nan)
    #    elif (score <= abs(sen_scores[r])) or np.isnan(sen_scores[r]):
    #        list_scores.append("R")
    #    elif (score > abs(sen_scores[r])) or np.isnan(score):
    #        list_scores.append("S")
    #    else:
    #        list_scores.append(np.nan)

    #unknown_df['Resistance/Susceptibility'] = list_scores
    #unknown_df = unknown_df[['species', 'gene or protein name', 'mutation', 'drug', 'Resistance/Susceptibility', 'pubmedid']]

    unknown_df = unknown_df[['species', 'gene or protein name', 'mutation', 'drug', 'Strongest resistance evidence reported', 'Strongest sensitivity evidence reported', 'pubmedid']]

    # make .html report
    f = open(output_file, 'w')

    # the html code which will go in the file GFG.html
    html_template = f"""<html>
    <head>
    <title>FungAMRseer Report of Identified Amino Acid Variants</title>
    <style>
            h1 {{
            text-align: center;
            }}
            body {{
            padding: 60px; /* Adds 60 pixels of padding on all four sides */
            }}
            table {{
                width: 60%;
                border-collapse: collapse;
                margin: 20px auto;
            }}
            th, td {{
                border: 1px solid black;
                padding: 8px;
                text-align: center;
            }}
            th {{
                background-color: #4CAF50;
                color: white;
            }}
            tr:nth-child(even) {{
                background-color: #f2f2f2;
            }}
            tr:hover {{background-color: #27BEF5;}}
        </style>
    </head>
    <body>
    <h1>FungAMRseer Report of Identified Amino Acid Variants</h1>
    <h2>Identified variants known by the <a href="https://card.mcmaster.ca/fungamrhome">FungAMR database</a></h2>

    {known_df.to_html()}

    <h2>Identified variants unknown by the <a href="https://card.mcmaster.ca/fungamrhome">FungAMR database</a></h2>

    {unknown_df.to_html()}
    <p style="text-align: right;"<br>Developed by Mathieu Giguere and the LandryLab,<br>2026</p>
    </body>
    </html>
    """

    # writing the code into the file
    f.write(html_template)

    # close the file
    f.close()