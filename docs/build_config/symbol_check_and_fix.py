import pandas as pd
import sys
file_from_refseq = sys.argv[1]
file_from_ncbi_gene_info = sys.argv[2]
out_file = sys.argv[3]
df1 = pd.read_csv(file_from_refseq, sep='\t', dtype=str, header=None, names=['GeneID', 'gene_symbol_vep'])
df2 = pd.read_csv(file_from_ncbi_gene_info, sep='\t', dtype=str, usecols=['GeneID', 'Symbol_from_nomenclature_authority', 'chromosome'])
df = pd.merge(df1, df2, on=['GeneID'], how='left')
df['checked'] = df.apply(lambda x: 'yes' if x['gene_symbol_vep'] == x['Symbol_from_nomenclature_authority'] else 'no', axis=1)
df.to_excel('ncbi_symbol_from_refseq_with_hgnc.xlsx', index=False)
df['gene_symbol_final'] = df['gene_symbol_vep']
print(f"{df.loc[(df['checked'] == 'no') & (df['Symbol_from_nomenclature_authority'] != '-') & (df['Symbol_from_nomenclature_authority'].notna())].shape[0]}" + ' gene symbol will change...')
df.loc[(df['checked'] == 'no') & (df['Symbol_from_nomenclature_authority'] != '-') & (df['Symbol_from_nomenclature_authority'].notna()), 'gene_symbol_final'] = df.loc[(df['checked'] == 'no') & (df['Symbol_from_nomenclature_authority'] != '-') & (df['Symbol_from_nomenclature_authority'].notna()), 'Symbol_from_nomenclature_authority']
df.to_csv(out_file, sep='\t', index=False, columns=['GeneID', 'gene_symbol_final'], header=False)