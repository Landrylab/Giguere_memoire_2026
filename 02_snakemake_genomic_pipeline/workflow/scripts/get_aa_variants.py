# from V3 get amino acid variants
import pandas as pd
import numpy as np
import re
from Bio.Seq import Seq
input_file = snakemake.input[0]
output_file = snakemake.output[0]

exon_sequences_file = "cds_sequences-20260723.tsv"
exon_bed_file = "cds-20260723.bed"

exon_sequences_df = pd.read_csv(exon_sequences_file, sep="\t", names=['id', 'seq'])
exon_info_df = pd.read_csv(exon_bed_file, sep="\t", names=['species', 'start', 'end', 'gene_ID', 'strand'])

exon_info_df['WT_nuc_seq'] = exon_sequences_df['seq']

def load_vcf(vcf_file):
    """Load VCF file into DataFrame."""
    calls = []
    with open(vcf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            chrom, pos, _id, ref, alt, qual = parts[0], int(parts[1]) - 1, parts[2], parts[3], parts[4], float(parts[5])  # adjusting POS to zero base here !
            calls.append((chrom, pos, ref, alt, qual))

    vcf_df = pd.DataFrame(calls, columns=["species", "alt_pos", "ref_nuc", "alt_nuc", "qual"])
    filtered_df = vcf_df[vcf_df['qual'] > 30]
    return filtered_df


def get_calls_in_genes(exon_df, vcf_df):
    exon_df['start'] = exon_df['start'].astype('Int64')
    exon_df['end'] = exon_df['end'].astype('Int64')
    vcf_df['alt_pos'] = vcf_df['alt_pos'].astype('Int64')
    
    #  Filter VCF calls to those inside genes.
    merged = pd.merge(exon_df, vcf_df, on="species", how="left")
    #  < for comparison with end, because zero based
    condition = (merged['alt_pos'] >= merged['start']) & \
                (merged['alt_pos'] < merged['end'])
    # Filter the DataFrame to keep only the rows that satisfy the condition
    merged_filtered = merged[condition]
    
    return merged_filtered

vcf_df = load_vcf(input_file)
exon_mut_df = get_calls_in_genes(exon_info_df, vcf_df)

if exon_mut_df.empty:
    # Opens 'example.txt' in write mode with UTF-8 encoding
    with open(output_file, "w", encoding="utf-8") as file:
        file.write("No variants in coding sequences")

else:

    # Create a list of mutations per exon
    exon_mut_list = (
        exon_mut_df.groupby(["species","gene_ID","start","end"])
        .apply(lambda x: list(zip(x.alt_pos, x.ref_nuc, x.alt_nuc)), include_groups=False)
        .reset_index(name="mutations")
    )

    exons_with_mutlist_df = exon_info_df.merge(
        exon_mut_list,
        on=["species","gene_ID","start","end"],
        how="left"
    )

    exons_with_mutlist_df["mutations"] = exons_with_mutlist_df["mutations"].apply(lambda x: x if isinstance(x,list) else [])

    '''
    def apply_muts(seq, muts, start):
        """muts = list of (pos, ref, alt) with 0-based pos"""
        lag = 0
        seq = list(seq)
        
        for pos, ref, alt in muts:

            alt = alt.split(",")[0]   # choose first allele     QUICK FIX FOR MULTIALLELIC VARIANTS

            pos_index = pos - np.int64(start) + lag
            if seq[pos_index].upper() != ref.upper():
                if len(ref) > 1:
                    seq[pos_index:(pos_index+len(ref))] = alt
                    lag = lag - (len(ref) - len(alt))
                else:
                    print(f"Warning: reference base {ref}{pos}{alt} does not match exon sequence {seq[pos_index]}")
            else:
                seq[pos_index] = alt
        return "".join(seq)
    '''

    def apply_muts(seq, muts, start):
        """
        Applies variants to a sequence.
        muts = list of (pos, ref, alt) with 0-based positions sorted by position.
        """
        lag = 0
        seq_list = list(seq)
        
        for pos, ref, alt in muts:
            alt = alt.split(",")[0]  # Take first allele for multiallelic sites
            
            pos_index = pos - int(start) + lag
            ref_len = len(ref)
            
            # Extract existing sequence chunk matching the reference length
            current_ref = "".join(seq_list[pos_index : pos_index + ref_len])
            
            if current_ref.upper() != ref.upper():
                print(f"Warning: reference base {ref} at position {pos} does not match sequence base {current_ref}")
                continue  # Skip invalid variant
                
            # Replace reference slice with alt sequence
            seq_list[pos_index : pos_index + ref_len] = list(alt)
            
            # Update lag based on length difference (len(alt) - len(ref))
            lag += len(alt) - ref_len

        return "".join(seq_list)

    exons_with_mutlist_df["mutated_exon"] = exons_with_mutlist_df.apply(
        lambda r: apply_muts(r["WT_nuc_seq"], r["mutations"], r["start"]),
        axis=1
    )

    # Concatenate exons
    wt_cds_per_gene_series = (
        exon_info_df.sort_values(["species","gene_ID","start"])
        .groupby(["species","gene_ID"])["WT_nuc_seq"]
        .apply("".join)
    )

    alt_cds_per_gene_series = (
        exons_with_mutlist_df.sort_values(["species","gene_ID","start"])
        .groupby(["species","gene_ID"])["mutated_exon"]
        .apply("".join)
    )

    wt_concat_df = wt_cds_per_gene_series.to_frame(name='WT_nuc_seq').reset_index()
    alt_concat_df = alt_cds_per_gene_series.to_frame(name='ALT_nuc_seq').reset_index()
    merged_concat_df = pd.merge(wt_concat_df, alt_concat_df, on=['species', 'gene_ID'], how='left')

    strand_df = exon_info_df[['gene_ID', 'strand']].drop_duplicates()

    merged_concat_df = pd.merge(merged_concat_df, strand_df, on='gene_ID', how='left')


    # Translate sequences
    def translate_seq(row, col_to_translate):
        from Bio.Seq import Seq
        coding_dna = Seq(row[col_to_translate])
        if row['strand'] == '-':
            coding_dna = coding_dna.reverse_complement()

        match row['species']:
            case 'Aspergillus_fumigatus' | 'Cryptococcus_neoformans' | 'Nakaseomyces_glabratus' | 'Pichia_kudriavzevii':
                chosen_table = 1
            case 'Candida_albicans' | 'Candidozyma_auris' | 'Candida_parapsilosis' | 'Candida_tropicalis':
                chosen_table = 12
            case _:
                chosen_table = 1
        
        return str(coding_dna.translate(table=chosen_table))

    merged_concat_df['WT_aa_seq'] = merged_concat_df.apply(translate_seq, axis=1, args=['WT_nuc_seq'])
    merged_concat_df['ALT_aa_seq'] = merged_concat_df.apply(translate_seq, axis=1, args=['ALT_nuc_seq'])

    import os
    merged_concat_df.to_csv(f"aa_variants/merged_concat_dfs/{os.path.splitext(os.path.basename(input_file))[0]}concat_df.csv", index=False)

    # amino acid variants
    def getDeltaAA(WT, MUT):
        list_mutations = []
        print(WT)
        print(MUT)
        for i, aa in enumerate(list(MUT)):
            if aa != list(WT)[i]:
                list_mutations.append(f'{list(WT)[i]}{i}{aa}')
        if len(list_mutations) == 0:
            return 0
        else:
            return list_mutations


    from Bio.Align import PairwiseAligner

    def get_mutation_strings(seq1, seq2):
        aligner = PairwiseAligner()
        aligner.mode = "global"   # full-length protein comparison
        aligner.match_score = 1
        aligner.mismatch_score = 0
        aligner.open_gap_score = -1
        aligner.extend_gap_score = -0.5

        alignment = aligner.align(seq1, seq2)[0]

        aligned1, aligned2 = alignment.aligned

        mutations = []
        pos1 = 0  # seq1 coordinate (1-based after increment)

        i1 = 0  # index in seq1
        i2 = 0  # index in seq2

        # Walk through the alignment blocks
        for (s1, e1), (s2, e2) in zip(aligned1, aligned2):

            # Handle gaps before this aligned block
            while i1 < s1 or i2 < s2:
                if i1 < s1:  # deletion
                    pos1 += 1
                    mutations.append(f"{seq1[i1]}{pos1}-")
                    i1 += 1

                elif i2 < s2:  # insertion
                    mutations.append(f"-{pos1}{seq2[i2]}")
                    i2 += 1

            # Handle aligned block (match or substitution)
            for a, b in zip(seq1[s1:e1], seq2[s2:e2]):
                pos1 += 1
                if a != b:
                    mutations.append(f"{a}{pos1}{b}")

            i1 = e1
            i2 = e2

        # Handle trailing gaps
        while i1 < len(seq1):
            pos1 += 1
            mutations.append(f"{seq1[i1]}{pos1}-")
            i1 += 1

        while i2 < len(seq2):
            mutations.append(f"-{pos1}{seq2[i2]}")
            i2 += 1

        if len(mutations) > 0:
            return mutations
        else:
            return float('nan')
        

    merged_concat_df['delta_AA'] = merged_concat_df.apply(lambda row: get_mutation_strings(row['WT_aa_seq'], row['ALT_aa_seq']), axis=1)

    all_aa_variants_df = merged_concat_df.dropna(subset=['delta_AA'])
    all_aa_var_exploded_df = all_aa_variants_df.explode('delta_AA')

    #import os
    all_aa_var_exploded_df.to_csv(f"aa_variants/merged_concat_dfs/{os.path.splitext(os.path.basename(input_file))[0]}var_seqs_df.csv", index=False)

    gene_names_df = pd.read_csv("gene_names-w-orthologs-w-newITS_2026-10-08.csv").drop(columns='Species').rename(columns={"Gene_ID": "gene_ID", "Gene name": "gene_name"})
    g_names_cleaned_df = gene_names_df.map(lambda x: x.strip() if isinstance(x, str) else x)

    simple_df = all_aa_var_exploded_df.drop(columns=['WT_nuc_seq', 'ALT_nuc_seq', 'WT_aa_seq', 'ALT_aa_seq'])
    # Remove tab characters from all string values
    simple_cleaned_df = simple_df.map(lambda x: x.strip() if isinstance(x, str) else x)

    simple_names_mutant_df = pd.merge(simple_cleaned_df, g_names_cleaned_df, on='gene_ID', how='left')
    export_df = simple_names_mutant_df[['species', 'gene_name','strand', 'delta_AA']].sort_values(by=['species', 'gene_name'])

    export_df.to_csv(output_file, index=False)