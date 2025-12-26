"""字段个性化处理
"""
from pyfaidx import Fasta
import pandas as pd


def fix_zygosity(df: pd.DataFrame, gender: str) -> pd.DataFrame:
    """男性性染色体的Zygosity修正

    :param df: 数据框包括'CHROM', 'Zygosity'信息, 性染色体名称包含X/Y
    :type df: pd.DataFrame
    :param gender: 性别male/Male/M
    :type gender: str
    :return: Zygosity修正后的数据框
    :rtype: pd.DataFrame
    """
    if gender in ['male', 'Male', 'M']:
        df.loc[(df['Zygosity'] == 'Hom') & (df['CHROM'].str.contains('X') | df['CHROM'].str.contains('Y')), 'Zygosity'] = 'Hemi'
    return df


def get_flank_seq(fasta: Fasta, variant_class: str, location: str) -> str:
    """获取变异侧翼序列

    :param fasta: 参考基因组
    :type fasta: Fasta
    :param variant_class: VEP VARIANT_CLASS
    :type variant_class: str
    :param location: VEP Location
    :type location: str
    :return: 变异侧翼序列
    :rtype: str
    """
    chromosome, region = location.split(':')
    pos = [int(i) for i in region.split('-')]
    if variant_class == 'insertion':
        # ins
        left = str(fasta.get_seq(chromosome, pos[0] - 4, pos[0]))
        right = str(fasta.get_seq(chromosome, pos[1], pos[1] + 4))
    else:
        # snv, del, delins
        left = str(fasta.get_seq(chromosome, pos[0] - 5, pos[0] - 1))
        right = str(fasta.get_seq(chromosome, pos[-1] + 1, pos[-1] + 5))
    return f'{left}.{right}'


def get_transcript_detail(info_dic: dict, location: str, transcript: str):
    """获取转录本的蛋白编号,cds_start,cds_end(ncRNA蛋白编号则为-,获取exon起始和终止位置),MANE status

    :param info_dic: 转录本,蛋白,信息
    :type info_dic: dict
    :param location: VEP Location
    :type location: str
    :param transcript: 转录本
    :type transcript: str
    :return: 蛋白编号,cds/exon起始和终止位置,MANE status
    :rtype: tuple
    """
    chromosome = location.split(':')[0]
    try:
        protein, start, end, status = info_dic[f'{chromosome}_{transcript}']['protein'], info_dic[f'{chromosome}_{transcript}']['cds_start'], info_dic[f'{chromosome}_{transcript}']['cds_end'], info_dic[f'{chromosome}_{transcript}']['MANE_status']
    except KeyError:
        protein, start, end, status = '-', '-', '-', '-'
        print(f'Transcript:{transcript} not found!')
    status = '-' if pd.isna(status) else status
    return protein, start, end, status


def get_exon_intron_id(exon: str, intron: str) -> str:
    """获取exon和intron的编号

    :param exon: VEP EXON
    :type exon: str
    :param intron: VEP INTRON
    :type intron: str
    :return: exon/intron编号
    :rtype: str
    """
    if exon != '-':
        exon_info = exon.split('/')
        suffix = 'E' if exon_info[0] == exon_info[1] else ''
        ex_in_id = f'EX{exon_info[0]}{suffix}'
    elif intron != '-':
        ex_in_id = f'IVS{intron.split("/")[0]}'
    else:
        ex_in_id = '-'
    return ex_in_id


def get_func_region(transcript: str, region: str) -> str:
    """获取基因功能区

    :param transcript: 转录本
    :type transcript: str
    :param region: 所有FuncRegion注释结果
    :type region: str
    :return: 匹配的FuncRegion注释结果
    :rtype: str
    """
    try:
        funcs = []
        for i in region.split(','):
            j = i.split('|')
            if j[0] == transcript and j[0] != '-':
                funcs.append(j[-3])
        func_region = '-'.join(set(funcs)) if funcs else '-'
    except IndexError:
        func_region = '-'
    return func_region


def get_rs_id(info: str) -> str:
    """获取rs编号

    :param info: VEP Existing_variation
    :type info: str
    :return: rs编号
    :rtype: str
    """
    try:
        rs = [i for i in info.split(',') if i.startswith('rs')][0]
    except IndexError:
        rs = '-'
    return rs


def get_first(annotation: str) -> str:
    """获取第一个annotation

    :param annotation: VEP注释字段内容
    :type annotation: str
    :return: ','分隔的第一个值
    :rtype: str
    """
    return annotation.split(',')[0]


def cal_max_af(af_list: list) -> str:
    """计算最大AF

    :param af_list: 频率信息列表
    :type af_list: list
    :return: 最大AF
    :rtype: str
    """
    af = set(af_list) - set(['.', '-', ''])
    try:
        max_af = str(max([float(a) for a in af]))
    except:
        max_af = '-'
    return max_af


def fix_splice_phgvs(phgvs: str, consequence: str, transcript: str) -> str:
    """修复splice phgvs

    :param phgvs: splice phgvs
    :type phgvs: str
    :return: 修复后的splice phgvs
    :rtype: str
    """
    if is_null(phgvs):
        if ('splice' in consequence or 'intron' in consequence) and transcript.startswith('NM_'):
            phgvs = 'p.?'
    return phgvs


def is_null(value: str) -> bool:
    """是否为空
    """
    return True if value in ['-', '.', ''] or pd.isna(value) else False
