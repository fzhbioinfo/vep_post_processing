import sys
import pandas as pd


def main():
    # refse gff中所有转录本信息
    gff = pd.read_csv(sys.argv[1], sep='\t', dtype=str)
    gff_select = gff.loc[gff['tag'] == 'RefSeq Select']
    refseq_select_info = gff_select[['transcript', 'gene_id']].drop_duplicates()
    # refseq转录本匹配MANE
    mane = pd.read_csv(sys.argv[2], sep='\t', dtype=str)
    mane['MANE_status'] = mane['MANE_status'].fillna('')
    mane_select = mane.loc[mane['MANE_status'].str.contains('MANE')].copy()
    mt_select = mane.loc[mane['chromosome'].str.contains('M')].copy()
    # 剩下的选择
    candidate = mane.loc[~(mane['MANE_status'].str.contains('MANE') | mane['chromosome'].str.contains('M'))].copy()
    # 去掉有mane的基因
    candidate = candidate.loc[~candidate['entrez_id'].isin(mane_select['entrez_id'].unique())].copy()
    # RefSeq Select
    candidate.loc[candidate['transcript'].isin(refseq_select_info['transcript']), 'MANE_status'] = 'RefSeq Select'
    refseq_select = candidate.loc[candidate['MANE_status'] == 'RefSeq Select'].copy()
    # 过滤refseq select基因
    candidate = candidate.loc[~candidate['entrez_id'].isin(refseq_select['entrez_id'].unique())].copy()
    # 剩下的选最长的
    candidate['len'] = candidate['cds_end'].astype(int) - candidate['cds_start'].astype(int) + 1
    # 选取最长的, 这里考虑了拟常染色体区的重复信息
    candidate.sort_values(by=['chromosome', 'entrez_id', 'len'], ascending=[True, True, False], inplace=True)
    candidate.drop_duplicates(subset=['chromosome', 'entrez_id'], inplace=True)
    candidate['MANE_status'] = 'Max Length'
    candidate.drop(columns=['len'], inplace=True)
    # 最终选择的转录本
    df = pd.concat([mane_select, mt_select, refseq_select, candidate], axis=0)
    df.sort_values(by=['chromosome', 'entrez_id'], inplace=True)
    # 纠正线粒体
    id_symbol = pd.read_csv(sys.argv[3], sep='\t', dtype=str, header=None, names=['entrez_id', 'symbol'])
    id_symbol_dic = id_symbol.set_index('entrez_id')['symbol'].to_dict()
    df['transcript'] = df.apply(lambda x: id_symbol_dic[x['entrez_id']] if x['chromosome'] == 'chrM' else x['transcript'], axis=1)
    df.to_csv(sys.argv[4], sep='\t', index=False)
    

if __name__ == '__main__':
    main()

