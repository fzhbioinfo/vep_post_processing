""""读取数据/配置
"""
from io import StringIO
import subprocess
import pandas as pd
import yaml
from .transform import vcf_to_dataframe, vcf_to_vep_bgianno_format
from .process import fix_zygosity


def read_conf(conf_file) -> dict:
    """读取配置文件

    :param conf_file: 配置文件路径
    :type conf_file: str
    :return: 配置文件内容字典
    :rtype: dict
    """
    with open(conf_file, 'r', encoding='utf-8') as y:
        conf_dic = yaml.load(y, Loader=yaml.FullLoader)
    return conf_dic


def read_vcf(vcf_file, gender, sample) -> pd.DataFrame:
    """读取vcf中信息,格式转换,并添加性别和样本编号

    :param vcf_file: vcf文件路径
    :type vcf_file: str
    :param gender: 性别
    :type gender: str
    :param sample: 样本编号
    :type sample: str
    :return: vcf中变异信息
    :rtype: pd.DataFrame
    """
    df = vcf_to_dataframe(vcf_file)
    df = fix_zygosity(df, gender)
    df = vcf_to_vep_bgianno_format(df)
    df['Gender'] = gender
    df['SampleID'] = sample
    return df


def read_vep_anno(vep_anno_file, rename_first_file) -> pd.DataFrame:
    """读取vep注释结果

    :param vep_anno_file: vep注释的结果文件
    :type vep_anno_file: str
    :return: vep注释的结果
    :rtype: pd.DataFrame
    """
    grep = 'zgrep' if vep_anno_file.endswith('.gz') else 'grep'
    df = pd.read_csv(StringIO(subprocess.getoutput(f'{grep} -v ^## {vep_anno_file}')), sep='\t', dtype=str)
    columns = df.columns.tolist()
    rename_first_df = pd.read_csv(rename_first_file, sep='\t', header=None, dtype=str)
    rename_first_df = rename_first_df.loc[rename_first_df[0].isin(columns)].copy()
    rename_first_dic = rename_first_df.set_index(0)[1].to_dict()
    df.rename(columns=rename_first_dic, inplace=True)
    return df


def read_trans_info(trans_info_file) -> dict:
    """读取基因注释信息

    :param trans_info_file: 基因注释信息文件
    :type trans_info_file: str
    :return: 基因注释信息字典
    :rtype: dict
    """
    info = pd.read_csv(trans_info_file, sep='\t', dtype=str)
    info.drop_duplicates(subset=['chromosome', 'transcript'], inplace=True)
    info.index = (info['chromosome'] + '_' + info['transcript']).tolist()
    info_dic = info.to_dict(orient='index')
    return info_dic


def read_gap_c_p(gap_c_p_file) -> dict:
    """转录本gap变异

    :param gap_c_p_file: 转录本gap变异文件路径
    :type gap_c_p_file: str
    :return: 转录本gap变异的字典
    :rtype: dict
    """
    g_c_p = pd.read_csv(gap_c_p_file, sep='\t', dtype=str)
    g_c_p['pHGVS3'] = g_c_p['pHGVS3'].fillna('-')
    g_c_p.drop_duplicates(subset=['Uploaded_variation', 'Feature'], inplace=True)
    g_c_p.index = (g_c_p['Uploaded_variation'] + '_' + g_c_p['Feature']).tolist()
    g_c_p_dic = g_c_p.to_dict(orient='index')
    return g_c_p_dic


def read_id(id_file) -> dict:
    """读取基因/转录本ID和对应内容

    :param id_file: 基因/转录本ID和对应内容文件路径
    :type id_file: str
    :return: 基因/转录本ID和对应内容的字典
    :rtype: dict
    """
    id_df = pd.read_csv(id_file, sep='\t', dtype=str, header=None)
    id_dic = id_df.set_index(0)[1].to_dict()
    return id_dic


def read_grantham(grantham_file) -> dict:
    """读取grantham内容

    :param grantham_file: grantham内容文件路径
    :type grantham_file: str
    :return: grantham内容的字典
    :rtype: dict
    """
    grantham_df = pd.read_csv(grantham_file, sep='\t', dtype=str, header=None)
    grantham_dic = grantham_df.set_index(0)[1].to_dict()
    return grantham_dic
