import sys
import pandas as pd
db = pd.read_csv(sys.argv[1], sep='\t', dtype=str)
db['number'] = db['number'].astype(int)
db_chrm = db.loc[db['chromosome'] == 'chrM'].copy()
db_chrm.drop_duplicates(subset=['transcript'], inplace=True)
db_chrm['number'] = 1
db_notchrm = db.loc[(db['chromosome'] != 'chrM') & (db['type'] == 'exon')].copy()
stat = db_notchrm.groupby(['transcript']).agg({'number': 'max'}).reset_index()
pd.concat([stat, db_chrm[['transcript', 'number']]], axis=0).to_csv(sys.argv[2], sep='\t', index=False, header=None)
