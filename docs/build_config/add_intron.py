import sys
import pandas as pd


def exon_to_intron(df: pd.DataFrame) -> pd.DataFrame:
    strand = df['strand'].values[0]
    transcript = df['transcript'].values[0]
    df.sort_values(by=['number'], inplace=True)
    if df['strand'].nunique() > 1:
        raise Exception(f'{transcript} strand should be the same')
    if df.shape[0] != df['number'].max():
        raise Exception(f'{transcript} exon number should be the same')
    if df.shape[0] == 1:
        print(f'{transcript} has only one exon')
    intron_info = []
    offset = 0
    for i in range(1, df.shape[0]):
        if strand == '+':
            intron_start = df['end'].values[i - 1] + 1
            intron_end = df['start'].values[i] - 1
            
        else:
            intron_start = df['end'].values[i] + 1
            intron_end = df['start'].values[i - 1] - 1
        if intron_start > intron_end:
            print(f'{transcript} num:{i} intron start > intron end')
            offset += 1
            continue
        real_num = i - offset
        intron_info.append({'start': intron_start, 'end': intron_end, 'type': 'intron', 'number': real_num})
    df_ = pd.concat([df, pd.DataFrame(intron_info)], axis=0)
    df_.ffill(inplace=True)
    return df_


def is_last(row, stat):
    numbers = stat.loc[(stat['chromosome'] == row.chromosome) & (stat['transcript'] == row.transcript) & (stat['type'] == row.type), 'number'].values
    if len(numbers) != 1:
        raise Exception(f'{row.transcript} unexpected exon number')
    if row.number == numbers[0]:
        return 'yes'
    else:
        return 'no'


def main():
    refseq_gff_tsv = sys.argv[1]
    out_file = sys.argv[2]
    chromosome = sys.argv[3]
    df = pd.read_csv(refseq_gff_tsv, sep='\t', dtype={'gene_id': str})
    if chromosome:
        df = df.loc[df['chromosome'] == chromosome].copy()
    result = []
    for row in df.drop_duplicates(subset=['chromosome', 'transcript']).itertuples():
        df_exon = df.loc[(df['chromosome'] == row.chromosome) & (df['transcript'] == row.transcript) & (df['type'] == 'exon')].copy()
        df_cds = df.loc[(df['chromosome'] == row.chromosome) & (df['transcript'] == row.transcript) & (df['type'] == 'CDS')].copy()
        if row.chromosome == 'chrM' and df_exon.empty and not df_cds.empty:
            df_exon = df_cds.copy()
            df_exon['type'] = 'exon'
            df_exon['ID'] = df_exon['type'] + '-' + df_cds['Parent'].str.split('-').str[-1] + '-' + df_cds['number'].astype(str)
        df_exon_intron = exon_to_intron(df_exon)
        result.append(pd.concat([df_exon_intron, df_cds], axis=0))
    df_final = pd.concat(result, axis=0)
    df_stat = df_final.groupby(['chromosome', 'transcript', 'type']).agg({'number': 'max'}).reset_index()
    df_final['is_last'] = df_final.apply(lambda row: is_last(row, df_stat), axis=1)
    df_final['feature'] = df_final['type'] + df_final['number'].astype(str)
    df_final.loc[df_final['type'].isin(['exon', 'CDS']) & (df_final['is_last'] == 'yes'), 'feature'] = df_final.loc[df_final['type'].isin(['exon', 'CDS']) & (df_final['is_last'] == 'yes'), 'feature'] + 'E'
    df_final.replace({'feature': {'exon': 'EX', 'intron': 'IVS'}}, inplace=True, regex=True)
    df_final.to_csv(out_file, sep='\t', index=False)


if __name__ == '__main__':
    main()
