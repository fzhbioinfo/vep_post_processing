import sys
import pandas as pd
import subprocess
from io import StringIO


def get_unique_pubmed_id(pmid, pmid_all):
    return '|'.join(set(pmid.split('|') + pmid_all.split('|')) - set(['']))


def main():
    # hgmd vcf
    hgmd_hg19_file = sys.argv[1]
    hgmd_hg38_file = sys.argv[2]
    hgmd_hg19 = pd.read_csv(StringIO(subprocess.getoutput(f'less {hgmd_hg19_file}|grep -v "^##"')), sep='\t', dtype=str)
    hgmd_hg38 = pd.read_csv(StringIO(subprocess.getoutput(f'less {hgmd_hg38_file}|grep -v "^##"')), sep='\t', dtype=str)
    all_mut_file = sys.argv[3]
    all_mut = pd.read_csv(all_mut_file, sep=',', dtype=str)
    # na替换方便后面unique处理
    all_mut['pmid'] = all_mut['pmid'].fillna('')
    all_mut['pmidAll'] = all_mut['pmidAll'].fillna('')
    # 获取unique后的pmid
    all_mut['PMID'] = all_mut.apply(lambda x: get_unique_pubmed_id(x['pmid'], x['pmidAll']), axis=1)
    acc_pmid = all_mut[['acc_num', 'PMID']].copy()
    acc_pmid.rename(columns={'acc_num': 'ID'}, inplace=True)
    hgmd_hg19[['ID']].merge(acc_pmid, how='left', on=['ID']).to_csv(sys.argv[4], sep='\t', index=False)
    hgmd_hg38[['ID']].merge(acc_pmid, how='left', on=['ID']).to_csv(sys.argv[5], sep='\t', index=False)


if __name__ == '__main__':
    main()

