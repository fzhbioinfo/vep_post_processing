import sys
import pandas as pd
mane_summary = sys.argv[1]
refseq_gff = sys.argv[2]
mane = pd.read_csv(mane_summary, sep='\t', dtype=str)
mane['entrez_id'] = mane['#NCBI_GeneID'].str.replace('GeneID:', '')
columns = ['GRCh38_chr', 'RefSeq_nuc', 'symbol', 'entrez_id', 'chr_strand', 'MANE_status']
mane = mane[columns].copy()
mane['Tran'] = mane['RefSeq_nuc'].str.split('.').str[0]
refseq = pd.read_csv(refseq_gff, sep='\t', header=None, dtype=str)
refseq_ = refseq[3].str.split('|', expand=True)
refseq_ = refseq_[[3, 2, 0, 1, 6, 7]].copy()
names = ['entrez_id', 'gene_symbol', 'transcript', 'protein', 'cds_start', 'cds_end']
refseq_.columns = names
refseq_['chromosome'] = refseq[0]
refseq_.drop_duplicates(inplace=True, subset=['chromosome', 'transcript'])
refseq_['Tran'] = refseq_['transcript'].str.split('.').str[0]
df = refseq_.merge(mane, on=['Tran', 'entrez_id'], how='left')
print(f'merge shape: {df.shape[0]}')
df.drop_duplicates(inplace=True, subset=['chromosome', 'transcript'])
print(f'merge drop_duplicates shape : {df.shape[0]}')
cols = ['chromosome', 'transcript', 'protein', 'entrez_id', 'cds_start', 'cds_end', 'MANE_status']
df[cols].to_csv(sys.argv[3], sep='\t', index=False)
