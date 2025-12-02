"""vcf格式转换, 空值vep注释/后处理默认都输出'-'
"""
from pyfaidx import Fasta
import pandas as pd
import allel


def vcf_to_dataframe(vcf_file) -> pd.DataFrame:
    """读取vcf文件并转换为dataframe, 提取和计算变异信息
    
    :param vcf_file: bgzip压缩的且有tbi索引的vcf文件(ALT必须是单等位基因)
    :type vcf_file: str
    :raises ValueError: 如果存在多突变碱基或ID列不为'.'
    :return: 变异信息数据框'CHROM', 'POS', 'REF', 'ALT', 'Zygosity', 'AD', 'Depth', 'Alt_Depth', 'Ratio', 'PGT', 'PID'
    :rtype: pd.DataFrame
    """
    # 输出的列
    columns = ['CHROM', 'POS', 'REF', 'ALT', 'Zygosity', 'AD', 'Depth', 'Alt_Depth', 'Ratio', 'PGT', 'PID']
    # 读取vcf文件,环境中需要安装tabix
    fields = ['variants/CHROM', 'variants/POS', 'variants/ID', 'variants/REF', 'variants/ALT', 'calldata/AD', 'calldata/GT', 'calldata/PGT', 'calldata/PID']
    arr = allel.read_vcf(vcf_file, fields=fields)
    if arr is None:
        return pd.DataFrame(columns=columns)
    # 检查ALT是否是单等位基因
    if set(arr['variants/ALT'][:, 1]) != {''}:
        raise ValueError('The ALT column in the VCF file is biallelic. Use bcftools norm to convert to monoallelic.')
    # vcf ID列必须是'.',否则影响与VEP注释结果的匹配
    if set(arr['variants/ID']) - {'.'}:
        raise ValueError('vcf ID column must be ".", otherwise effect VEP annotation Uploaded_variation column!')
    # 基本变异信息
    df = pd.DataFrame({'CHROM': arr['variants/CHROM'], 'POS': arr['variants/POS'], 'REF': arr['variants/REF'], 'ALT': arr['variants/ALT'][:, 0]})
    df['REF'] = df['REF'].str.upper()
    df['ALT'] = df['ALT'].str.upper()
    # Zygosity判断
    if 'calldata/GT' in arr.keys():
        df['GT'] = ['/'.join(i) for i in arr['calldata/GT'].squeeze(1).astype(str)]
        df['Zygosity'] = 'Het'
        df.loc[df['GT'] == '1/1', 'Zygosity'] = 'Hom'
        df.loc[df['GT'] == '0/0', 'Zygosity'] = 'N'
    else:
        df['GT'] = '-'
        df['Zygosity'] = '-'
    # 计算depth和ratio, AD与vcf中的DP值会有差异, 用DP算ratio会偏低, 统一用AD算
    if 'calldata/AD' in arr.keys():
        ad = arr['calldata/AD'].squeeze(1)
        df['DP_1'] = ad[:, 0]
        df['DP_2'] = ad[:, 1]
        df['AD'] = df['DP_1'].astype(str) + ',' + df['DP_2'].astype(str)
        # df.loc[df['GT'] == '1/0', 'AD'] = df.loc[df['GT'] == '1/0', 'DP_2'].astype(str) + ',' + df.loc[df['GT'] == '1/0', 'DP_1'].astype(str)
        df['Depth'] = df['DP_1'] + df['DP_2']
        # 对于1/2的位点总深度进行处理
        df_dup = df[df.duplicated(subset=['CHROM', 'POS'], keep=False)].copy()
        if not df_dup.empty:
            df_dup_stat = df_dup.groupby(['CHROM', 'POS']).agg({'DP_1': 'sum', 'DP_2': 'sum'})
            df_dup_stat['DP_1'] = df_dup_stat['DP_1'] * 0.5
            df_dup_stat['DP'] = df_dup_stat['DP_1'] + df_dup_stat['DP_2']
            dp_dic = df_dup_stat['DP'].to_dict()
            for chrom, pos in dp_dic:
                df.loc[(df['CHROM'] == chrom) & (df['POS'] == pos), 'Depth'] = int(dp_dic[(chrom, pos)])
        df['Alt_Depth'] = df['DP_2']
        # df.loc[df['GT'] == '1/0', 'Alt_Depth'] = df.loc[df['GT'] == '1/0', 'DP_1']
        df['Ratio'] = (df['Alt_Depth'] / df['Depth']).round(4)
        df['Ratio'] = df['Ratio'].fillna(0)
    else:
        df['AD'] = '-'
        df['Depth'] = '-'
        df['Alt_Depth'] = '-'
        df['Ratio'] = '-'
    # PGT和PID
    if 'calldata/PGT' in arr.keys() and 'calldata/PID' in arr.keys():
        df['PGT'] = arr['calldata/PGT'].squeeze(1)
        df['PID'] = arr['calldata/PID'].squeeze(1)
        df['PGT'] = df['PGT'].str.replace(r'^\s*$', '-', regex=True)
        df['PID'] = df['PID'].str.replace(r'^\s*$', '-', regex=True)
    else:
        df['PGT'] = '-'
        df['PID'] = '-'
    # 过滤掉无ALT的变异
    df = df.loc[df['ALT'] != '*']
    return df[columns].copy()


def vcf_judge_mutype(df: pd.DataFrame) -> pd.DataFrame:
    """vcf格式判断突变类型

    :param df: 变异信息数据框包括'CHROM', 'POS', 'REF', 'ALT'
    :type df: pd.DataFrame
    :raises ValueError: 如果是未知的突变类型
    :return: 变异信息数据框新增'MuType'
    :rtype: pd.DataFrame
    """
    # 突变类型判断, 注意delins可能有两种写法, 例: TAT -> TGGC or AT -> GGC
    df['MuType'] = 'unknown'
    df.loc[(df['REF'].str.len() == 1) & (df['ALT'].str.len() == 1), 'MuType'] = 'snv'
    df.loc[(df['REF'].str.len() == 1) & (df['ALT'].str.len() > 1), 'MuType'] = 'ins'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() == 1), 'MuType'] = 'del'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() > 1) & (df['REF'].str[0] == df['ALT'].str[0]), 'MuType'] = 'delins_eq'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() > 1) & (df['REF'].str[0] != df['ALT'].str[0]), 'MuType'] = 'delins_neq'
    df.loc[(df['REF'].str.len() == 1) & (df['ALT'].str.len() > 1) & (df['REF'].str[0] != df['ALT'].str[0]), 'MuType'] = 'delins_neq'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() == 1) & (df['REF'].str[0] != df['ALT'].str[0]), 'MuType'] = 'delins_neq'
    if 'unknown' in df['MuType'].unique():
        raise ValueError('Unexpected MuType!')
    return df


def vep_to_vcf_format(df: pd.DataFrame, fasta: Fasta) -> pd.DataFrame:
    """vep格式转成vcf格式, 变异的染色体名称必须与fasta文件中一致

    :param df: 变异信息数据框包括'Uploaded_variation', 列内容必须是chr3_78656026_A/G类似这种格式
    :type df: pd.DataFrame
    :raises ValueError: 如果是未知的突变类型
    :return: 变异信息数据框新增'CHROM', 'POS', 'REF', 'ALT', 'MuType'
    :rtype: pd.DataFrame
    """
    df.reset_index(drop=True, inplace=True)
    df['CHROM'] = df['Uploaded_variation'].str.split('_').str[0]
    df['POS'] = df['Uploaded_variation'].str.split('_').str[1]
    df['POS'] = df['POS'].astype(int)
    df['REF'] = df['Uploaded_variation'].str.split('_').str[-1].str.split('/').str[0]
    df['ALT'] = df['Uploaded_variation'].str.split('_').str[-1].str.split('/').str[-1]
    df['MuType'] = 'unknown'
    df.loc[(df['REF'].str.len() == 1) & (df['ALT'].str.len() == 1) & (df['REF'] != '-') & (df['ALT'] != '-'), 'MuType'] = 'snv'
    df.loc[df['REF'] == '-', 'MuType'] = 'ins'
    df.loc[df['ALT'] == '-', 'MuType'] = 'del'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() > 1) & (df['REF'].str[0] == df['ALT'].str[0]), 'MuType'] = 'delins_eq'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() > 1) & (df['REF'].str[0] != df['ALT'].str[0]), 'MuType'] = 'delins_neq'
    df.loc[(df['REF'].str.len() > 1) & (df['ALT'].str.len() == 1) & (df['REF'].str[0] != df['ALT'].str[0]) & (df['ALT'] != '-'), 'MuType'] = 'delins_neq'
    df.loc[(df['REF'].str.len() == 1) & (df['ALT'].str.len() > 1) & (df['REF'].str[0] != df['ALT'].str[0]) & (df['REF'] != '-'), 'MuType'] = 'delins_neq'
    if 'unknown' in df['MuType'].unique():
        raise ValueError('Unexpected MuType!')
    df.loc[df['MuType'].isin(['ins', 'del']), 'POS'] = df.loc[df['MuType'].isin(['ins', 'del']), 'POS'] - 1
    for i in range(df.shape[0]):
        chrom = df.loc[i, 'CHROM']
        mut_type = df.loc[i, 'MuType']
        pos = df.loc[i, 'POS']
        if mut_type == 'ins':
            base = str(fasta.get_seq(chrom, pos, pos)).upper()
            df.loc[i, 'REF'] = base
            df.loc[i, 'ALT'] = base + df.loc[i, 'ALT']
        elif mut_type == 'del':
            base = str(fasta.get_seq(chrom, pos, pos)).upper()
            df.loc[i, 'ALT'] = base
            df.loc[i, 'REF'] = base + df.loc[i, 'REF']
    return df


def bgianno_to_vcf_format(df: pd.DataFrame, fasta: Fasta) -> pd.DataFrame:
    """bgianno格式转成vcf格式, 变异的染色体名称必须与fasta文件中一致

    :param df: 变异信息数据框包括'#Chr', 'Start', 'Stop', 'Ref', 'Call'
    :type df: pd.DataFrame
    :raises ValueError: 如果是未知的突变类型
    :return: 变异信息数据框新增'CHROM', 'POS', 'REF', 'ALT', 'MuType'
    :rtype: pd.DataFrame
    """
    df.reset_index(drop=True, inplace=True)
    df['MuType'] = 'unknown'
    df.loc[df['Ref'] == '.', 'MuType'] = 'ins'
    df.loc[df['Call'] == '.', 'MuType'] = 'del'
    df.loc[(df['Ref'].map(len) == 1) & (df['Call'].map(len) == 1) & (df['Ref'] != '.') & (df['Call'] != '.'), 'MuType'] = 'snv'
    df.loc[(df['Ref'].str.len() > 1) & (df['Call'].str.len() > 1) & (df['Ref'].str[0] != df['Call'].str[0]), 'MuType'] = 'delins_neq'
    df.loc[(df['Ref'].str.len() > 1) & (df['Call'].str.len() == 1) & (df['Ref'].str[0] != df['Call'].str[0]) & (df['Call'] != '.'), 'MuType'] = 'delins_neq'
    df.loc[(df['Ref'].str.len() == 1) & (df['Call'].str.len() > 1) & (df['Ref'].str[0] != df['Call'].str[0]) & (df['Ref'] != '.'), 'MuType'] = 'delins_neq'
    if 'unknown' in df['MuType'].unique():
        raise ValueError('Unexpected MuType!')
    df['CHROM'] = df['#Chr']
    df['POS'] = df['Stop']
    df.loc[df['MuType'].isin(['del', 'delins_neq']), 'POS'] = df.loc[df['MuType'].isin(['del', 'delins_neq']), 'Start']
    df['REF'] = df['Ref']
    df['ALT'] = df['Call']
    for i in range(df.shape[0]):
        chrom = df.loc[i, 'CHROM']
        pos = df.loc[i, 'POS']
        if df.loc[i, 'MuType'] == 'ins':
            base = str(fasta.get_seq(chrom, pos, pos)).upper()
            df.loc[i, 'REF'] = base
            df.loc[i, 'ALT'] = base + df.loc[i, 'ALT']
        elif df.loc[i, 'MuType'] == 'del':
            base = str(fasta.get_seq(chrom, pos, pos)).upper()
            df.loc[i, 'ALT'] = base
            df.loc[i, 'REF'] = base + df.loc[i, 'REF']
        # 统一delins的vcf格式
        elif df.loc[i, 'MuType'] == 'delins_neq':
            base = str(fasta.get_seq(chrom, pos, pos)).upper()
            df.loc[i, 'REF'] = base + df.loc[i, 'REF']
            df.loc[i, 'ALT'] = base + df.loc[i, 'ALT']
            df.loc[i, 'MuType'] = 'delins_eq'
    return df


def vcf_to_bgianno_format(df: pd.DataFrame) -> pd.DataFrame:
    """vcf格式转换为bgianno格式

    :param df: 变异信息数据框包括'CHROM', 'POS', 'REF', 'ALT', 'MuType'
    :type df: pd.DataFrame
    :return: 变异信息数据框新增'#Chr', 'Start', 'Stop', 'Ref', 'Call'
    :rtype: pd.DataFrame
    """
    # 根据vcf格式生成bgianno格式
    df['#Chr'] = df['CHROM']
    df['Start'] = df['POS'] - 1
    df['Stop'] = df['POS']
    df['Ref'] = df['REF']
    df['Call'] = df['ALT']
    df.loc[df['MuType'] == 'ins', 'Ref'] = '.'
    df.loc[df['MuType'] == 'ins', 'Call'] = df.loc[df['MuType'] == 'ins', 'ALT'].str[1:]
    df.loc[df['MuType'] == 'del', 'Call'] = '.'
    df.loc[df['MuType'] == 'del', 'Ref'] = df.loc[df['MuType'] == 'del', 'REF'].str[1:]
    df.loc[df['MuType'] == 'ins', 'Start'] = df.loc[df['MuType'] == 'ins', 'Stop']
    df.loc[df['MuType'] == 'del', 'Start'] = df.loc[df['MuType'] == 'del', 'Stop']
    df.loc[df['MuType'] == 'del', 'Stop'] = df.loc[df['MuType'] == 'del', 'Stop'] + df.loc[df['MuType'] == 'del', 'Ref'].str.len()
    df.loc[df['MuType'] == 'delins_eq', 'Stop'] = df.loc[df['MuType'] == 'delins_eq', 'Start'] + df.loc[df['MuType'] == 'delins_eq', 'Ref'].str.len()
    df.loc[df['MuType'] == 'delins_eq', 'Start'] = df.loc[df['MuType'] == 'delins_eq', 'POS']
    df.loc[df['MuType'] == 'delins_eq', 'Ref'] = df.loc[df['MuType'] == 'delins_eq', 'REF'].str[1:]
    df.loc[df['MuType'] == 'delins_eq', 'Call'] = df.loc[df['MuType'] == 'delins_eq', 'ALT'].str[1:]
    df.loc[df['MuType'] == 'delins_neq', 'Stop'] = df.loc[df['MuType'] == 'delins_neq', 'Start'] + df.loc[df['MuType'] == 'delins_neq', 'Ref'].str.len()
    return df


def vcf_to_vep_format(df: pd.DataFrame) -> pd.DataFrame:
    """vcf格式转换为vep格式

    :param df: 变异信息数据框包括'CHROM', 'POS', 'REF', 'ALT', 'MuType'
    :type df: pd.DataFrame
    :return: 变异信息数据框新增'Uploaded_variation'
    :rtype: pd.DataFrame
    """
    # 根据vcf格式生成vep格式, snv与delins_neq, delins_eq一致
    df['Uploaded_variation'] = df['CHROM'].astype(str) + '_' + df['POS'].astype(str) + '_' + df['REF'] + '/' + df['ALT']
    df.loc[df['MuType'] == 'ins', 'Uploaded_variation'] = df.loc[df['MuType'] == 'ins', 'CHROM'].astype(str) + '_' + (df.loc[df['MuType'] == 'ins', 'POS'] + 1).astype(str) + '_' + '-' + '/' + df.loc[df['MuType'] == 'ins', 'ALT'].str[1:]
    df.loc[df['MuType'] == 'del', 'Uploaded_variation'] = df.loc[df['MuType'] == 'del', 'CHROM'].astype(str) + '_' + (df.loc[df['MuType'] == 'del', 'POS'] + 1).astype(str) + '_' + df.loc[df['MuType'] == 'del', 'REF'].str[1:] + '/' + '-'
    return df


def vcf_to_vep_bgianno_format(df: pd.DataFrame) -> pd.DataFrame:
    """vcf格式转换为vep和bgianno格式

    :param df: 变异信息数据框包括'CHROM', 'POS', 'REF', 'ALT'
    :type df: pd.DataFrame
    :return: 变异信息数据框新增'Uploaded_variation', '#Chr', 'Start', 'Stop', 'Ref', 'Call', 'MuType'
    :rtype: pd.DataFrame
    """
    # 突变类型判断
    df = vcf_judge_mutype(df)
    df = vcf_to_vep_format(df)
    df = vcf_to_bgianno_format(df)
    return df


def vep_to_vcf_bgianno_format(df: pd.DataFrame, fasta: Fasta) -> pd.DataFrame:
    """vep格式转换为vcf和bgianno格式

    :param df: 变异信息数据框包括'Uploaded_variation', 列内容必须是chr3_78656026_A/G类似这种格式
    :type df: pd.DataFrame
    :param fasta: 参考基因组fasta
    :type fasta: Fasta
    :return: 变异信息数据框新增'CHROM', 'POS', 'REF', 'ALT', '#Chr', 'Start', 'Stop', 'Ref', 'Call', 'MuType'
    :rtype: pd.DataFrame
    """
    df = vep_to_vcf_format(df, fasta)
    df = vcf_to_bgianno_format(df)
    return df


def bgianno_to_vcf_vep_format(df: pd.DataFrame, fasta: Fasta) -> pd.DataFrame:
    """bgianno格式转换为vcf和vep格式

    :param df: 变异信息数据框包括'#Chr', 'Start', 'Stop', 'Ref', 'Call'
    :type df: pd.DataFrame
    :param fasta: 参考基因组fasta
    :type fasta: Fasta
    :return: 变异信息数据框新增'CHROM', 'POS', 'REF', 'ALT', 'Uploaded_variation', 'MuType'
    :rtype: pd.DataFrame
    """
    df = bgianno_to_vcf_format(df, fasta)
    df = vcf_to_vep_format(df)
    return df
