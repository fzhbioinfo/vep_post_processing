"""提取并构造基因转录本exon和cds等信息
"""
import sys
import allel
gff = sys.argv[1]
out_file = sys.argv[2]
# 读取数据
attrs = ['ID', 'Parent', 'gbkey', 'gene', 'Name', 'transcript_id', 'tag', 'Dbxref']
df = allel.gff3_to_dataframe(gff, attributes=attrs)
# 过滤染色体和线粒体
df_chr = df.loc[(df['seqid'] == 'NC_012920.1') | (df['seqid'].str.startswith('NC_0000'))].copy()
# 染色体名映射
chromosomes = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY', 'chrM']
chr_dic = {seqid: f'{chromosomes[i]}' for i, seqid in enumerate(df_chr['seqid'].unique())}
print('染色体名映射:')
print(chr_dic)
# 改名
df_chr['chromosome'] = df_chr['seqid'].map(chr_dic)
# 过滤exon和cds
df_exon_cds = df_chr.loc[df_chr['type'].isin(['exon', 'CDS'])].copy()
# 提取基因ID
df_exon_cds['gene_id'] = df_exon_cds['Dbxref'].str.extract(r'GeneID:(\d+)')
print('检查GeneID是否有空:')
print(df_exon_cds.loc[df_exon_cds['gene_id'].isna()])
# 线粒体基因名和转录本处理
df_exon_cds.loc[df_exon_cds['chromosome'] == 'chrM', 'gene'] = 'MT-' + df_exon_cds.loc[df_exon_cds['chromosome'] == 'chrM', 'gene']
df_exon_cds.loc[df_exon_cds['chromosome'] == 'chrM', 'transcript_id'] = df_exon_cds.loc[df_exon_cds['chromosome'] == 'chrM', 'gene']
#for gene in df_exon_cds.loc[df_exon_cds['chromosome'] == 'chrM', 'gene'].unique():
#    df_chrm_gene = df_exon_cds.loc[(df_exon_cds['chromosome'] == 'chrM') & (df_exon_cds['gene'] == gene)]
#    if 'CDS' in df_chrm_gene['type'].values:
#        df_exon_cds.loc[(df_exon_cds['chromosome'] == 'chrM') & (df_exon_cds['gene'] == gene), 'transcript_id'] = 'NM_' + gene
#    elif 'exon' in df_chrm_gene['type'].values:
#        df_exon_cds.loc[(df_exon_cds['chromosome'] == 'chrM') & (df_exon_cds['gene'] == gene), 'transcript_id'] = 'NR_' + gene
# 给染色体cds的转录本处理
df_exon_cds.loc[(df_exon_cds['type'] == 'CDS') & (df_exon_cds['chromosome'] != 'chrM'), 'transcript_id'] = df_exon_cds.loc[(df_exon_cds['type'] == 'CDS') & (df_exon_cds['chromosome'] != 'chrM'), 'Parent'].str.split('-').str[1]
# check
print('非NM/NR转录本:')
print(df_exon_cds.loc[~(df_exon_cds['transcript_id'].str.startswith('NM_') | df_exon_cds['transcript_id'].str.startswith('NR_'))])
df_final = df_exon_cds.loc[df_exon_cds['transcript_id'].str.startswith('NM_') | df_exon_cds['transcript_id'].str.startswith('NR_') | df_exon_cds['chromosome'].isin(['chrM'])].copy()
# 给exon和cds编号
try:
    chrom = sys.argv[3]
except IndexError:
    chrom = None
if chrom:
    df_final = df_final.loc[df_final['chromosome'] == chrom].copy()
df_final['number'] = 0
df_final.loc[df_final['type'] == 'exon', 'number'] = df_final.loc[df_final['type'] == 'exon', 'ID'].str.split('-').str[-1].astype(int)
df_final.sort_values(by=['chromosome', 'start', 'end'], inplace=True)
df_final_cds_uni = df_final.loc[df_final['type'] == 'CDS'].drop_duplicates(['chromosome', 'gene_id', 'transcript_id'])
for row in df_final_cds_uni.itertuples(False):
    df_gene_t = df_final.loc[(df_final['gene_id'] == row.gene_id) & (df_final['transcript_id'] == row.transcript_id) & (df_final['chromosome'] == row.chromosome) & (df_final['type'] == 'CDS')]
    strand = df_gene_t['strand'].values[0]
    if strand == '+':
        if not df_gene_t.empty:
            df_final.loc[(df_final['gene_id'] == row.gene_id) & (df_final['transcript_id'] == row.transcript_id) & (df_final['chromosome'] == row.chromosome) & (df_final['type'] == 'CDS'), 'number'] = range(1, df_gene_t.shape[0] + 1)
    else:
        if not df_gene_t.empty:
            df_final.loc[(df_final['gene_id'] == row.gene_id) & (df_final['transcript_id'] == row.transcript_id) & (df_final['chromosome'] == row.chromosome) & (df_final['type'] == 'CDS'), 'number'] = list(reversed(range(1, df_gene_t.shape[0] + 1)))
if 0 in df_final['number'].tolist():
    raise ValueError('error exon/cds number')
df_final.rename(columns={'transcript_id': 'transcript'}, inplace=True)
columns = ['chromosome', 'start', 'end', 'transcript', 'gene', 'gene_id', 'strand', 'type', 'tag', 'ID', 'number', 'Parent']
df_final.to_csv(out_file, index=False, columns=columns, sep='\t')
