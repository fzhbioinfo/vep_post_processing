import pandas as pd
id_symbol_37 = pd.read_csv('id_symbol_GRCh37.txt', sep='\t', dtype=str, header=None, names=['entrez_id', 'gene_symbol'])
id_symbol_38 = pd.read_csv('id_symbol_GRCh38.txt', sep='\t', dtype=str, header=None, names=['entrez_id', 'gene_symbol'])
id_37_dic = id_symbol_37.set_index('entrez_id')['gene_symbol'].to_dict()
id_38_dic = id_symbol_38.set_index('entrez_id')['gene_symbol'].to_dict()
result = []
for i in set(id_symbol_37['entrez_id'].unique()) | set(id_symbol_38['entrez_id'].unique()):
    if i in id_38_dic:
        result.append({'entrez_id': i, 'gene_symbol': id_38_dic[i]})
    else:
        result.append({'entrez_id': i, 'gene_symbol': id_37_dic[i]})
df = pd.DataFrame(result)
df.to_csv('id_symbol.txt', sep='\t', index=False, header=False)
