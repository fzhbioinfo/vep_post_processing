"""过滤
"""
import pandas as pd


CONSEQUENCE_PRIORITY = {
    'splice_acceptor_variant': 1,
    'splice_donor_variant': 1,
    'stop_gained': 1,
    'frameshift_variant': 1,
    'stop_lost': 1,
    'start_lost': 1,
    'inframe_insertion': 2,
    'inframe_deletion': 2,
    'missense_variant': 3,
    'protein_altering_variant': 4,
    'splice_donor_5th_base_variant': 5,
    'splice_region_variant': 5,
    'splice_donor_region_variant': 5,
    'splice_polypyrimidine_tract_variant': 5,
    'incomplete_terminal_codon_variant': 6,
    'start_retained_variant': 7,
    'stop_retained_variant': 7,
    'synonymous_variant': 8,
    'coding_sequence_variant': 8,
    'mature_miRNA_variant': 9,
    '5_prime_UTR_variant': 9,
    '3_prime_UTR_variant': 9,
    'non_coding_transcript_exon_variant': 9,
    'intron_variant': 9,
    'NMD_transcript_variant': 9,
    'non_coding_transcript_variant': 9,
    'coding_transcript_variant': 9,
    'upstream_gene_variant': 10,
    'downstream_gene_variant': 10,
    'TFBS_ablation': 11,
    'TFBS_amplification': 11,
    'TF_binding_site_variant': 11,
    'regulatory_region_ablation': 11,
    'regulatory_region_amplification': 11,
    'regulatory_region_variant': 11,
    'intergenic_variant': 12,
    'sequence_variant': 12,
}


def filter_list(df: pd.DataFrame, _list: list, column: str, keep: bool, tag: str) -> pd.DataFrame:
    """过滤/保留列表中内容并返回被过滤的内容
    """
    df_in = df.copy()
    if keep:
        df = df.loc[df[column].isin(_list)].copy()
    else:
        df = df.loc[~df[column].isin(_list)].copy()
    df_out = df.copy()
    filtered = filered_variant(df_in, df_out, tag)
    return df, filtered


def filered_variant(df_in: pd.DataFrame, df_out: pd.DataFrame, tag: str) -> pd.DataFrame:
    """返回被过滤的内容和原因
    """
    df_in['Key'] = df_in['Uploaded_variation'] + df_in['Feature']
    df_out['Key'] = df_out['Uploaded_variation'] + df_out['Feature']
    filtered = df_in.loc[~df_in['Key'].isin(df_out['Key'].tolist())].copy()
    filtered['filtered_reason'] = tag
    filtered.drop(columns=['Key'], inplace=True)
    return filtered


def filter_redundancy(df: pd.DataFrame, special_vars: list=[]) -> pd.DataFrame:
    """过滤冗余变异(临近多基因的变异), 特殊的变异不过滤
    """
    df.reset_index(drop=True, inplace=True)
    df['is_duplicated'] = 'No'
    df.loc[df.duplicated(subset=['Uploaded_variation'], keep=False), 'is_duplicated'] = 'Yes'
    df['drop'] = 'No'
    for key in df.loc[df['is_duplicated'] == 'Yes', 'Uploaded_variation'].unique():
        drop_dic = {}
        for index in df.loc[df['Uploaded_variation'] == key].index:
            consequence = df.loc[index, 'Consequence']
            transcript = df.loc[index, 'Feature']
            gene = df.loc[index, 'Gene']
            genes_overlap = df.loc[index, 'Genes_Overlap']
            if ('stream' in consequence or gene not in genes_overlap.split(',')) and (key not in special_vars):
                drop_dic[index] = {'Uploaded_variation': key, 'Consequence': consequence, 'Feature': transcript, 'Gene': gene, 'Genes_Overlap': genes_overlap, 'drop': 'Yes'}
            else:
                drop_dic[index] = {'Uploaded_variation': key, 'Consequence': consequence, 'Feature': transcript, 'Gene': gene, 'Genes_Overlap': genes_overlap, 'drop': 'No'}
        is_drop = [drop_dic[i]['drop'] for i in drop_dic]
        if 'No' in is_drop and 'Yes' in is_drop:
            for i, _ in drop_dic.items():
                print(drop_dic[i])
                if drop_dic[i]['drop'] == 'Yes':
                    df.loc[i, 'drop'] = 'Yes'
    df = df.loc[df['drop'] == 'No'].copy()
    df.drop(columns=['is_duplicated', 'drop'], inplace=True)
    return df


def select_more_severe(df: pd.DataFrame, special_vars: list=[]) -> pd.DataFrame:
    """选择影响更严重变异, 特殊的变异不过滤
    """
    df.reset_index(drop=True, inplace=True)
    df['is_duplicated'] = 'No'
    df.loc[df.duplicated(subset=['Uploaded_variation'], keep=False), 'is_duplicated'] = 'Yes'
    df['drop'] = 'No'
    for key in df.loc[df['is_duplicated'] == 'Yes', 'Uploaded_variation'].unique():
        drop_dic = {}
        prior = []
        df_key = df.loc[df['Uploaded_variation'] == key]
        for index in df_key.index:
            consequence = df.loc[index, 'Consequence']
            consequence = consequence.split(',')[0] if ',' in consequence else consequence
            transcript = df.loc[index, 'Feature']
            gene = df.loc[index, 'Gene']
            genes_overlap = df.loc[index, 'Genes_Overlap']
            drop_dic[index] = {'Uploaded_variation': key, 'Consequence': consequence, 'Feature': transcript, 'Gene': gene, 'Genes_Overlap': genes_overlap, 'drop': 'No'}
            if consequence in CONSEQUENCE_PRIORITY:
                prior.append(CONSEQUENCE_PRIORITY[consequence])
            else:
                prior.append(0)
        # 非0最小的priority和index编号
        try:
            min_prior = min(set(prior) - {0})
        except ValueError:
            # 如果consequence不在字典中，则不过滤
            min_prior = 99
        drop_index_num = [k for k, j in enumerate(prior) if j > min_prior]
        for n in drop_index_num:
            if drop_dic[df_key.index[n]]['Uploaded_variation'] not in special_vars:
                drop_dic[df_key.index[n]]['drop'] = 'Yes'
        is_drop = [drop_dic[i]['drop'] for i in drop_dic]
        if 'No' in is_drop and 'Yes' in is_drop:
            for i, _ in drop_dic.items():
                print(drop_dic[i])
                if drop_dic[i]['drop'] == 'Yes':
                    df.loc[i, 'drop'] = 'Yes'
    df = df.loc[df['drop'] == 'No'].copy()
    df.drop(columns=['is_duplicated', 'drop'], inplace=True)
    return df
