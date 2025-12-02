"""字段内容映射/注释
"""
import os
import re
import pandas as pd
from pysam import TabixFile


def get_symbol(id_symbol_dic: dict, gene_id: str) -> str:
    """获取基因名称

    :param id_symbol_dic: EntrezID与基因名称映射
    :type id_symbol_dic: dict
    :param gene_id: 基因ID
    :type gene_id: str
    :return: 基因名称
    :rtype: str
    """
    try:
        symbol = id_symbol_dic[gene_id]
    except KeyError:
        symbol = '-'
        print(f'EntrezID:{gene_id} not found!')
    return symbol


def get_info(info_dic: dict, _id: str) -> str:
    """获取字典key内容

    :param info_dic: 信息字典
    :type info_dic: dict
    :param _id: key
    :type _id: str
    :return: 信息
    :rtype: str
    """
    return info_dic.get(_id, '-')


def get_var_type(variant_class: str) -> str:
    """突变类型转化

    :param variant_class: VEP VARIANT_CLASS
    :type variant_class: str
    :raises ValueError: 如果是非预期的类型
    :return: 突变类型
    :rtype: str
    """
    class_dic = {'SNV':'snv', 'indel': 'delins', 'deletion': 'del', 'insertion': 'ins', 'substitution': 'delins'}
    try:
        var_type = class_dic[variant_class]
    except KeyError:
        var_type ='-'
        print(f'Unexpected variant_class! {variant_class} not in {class_dic.keys()}.')
    return var_type


def change_clinvar_star(annotation: str) -> str:
    """改变ClinVar_STAR结果

    :param annotation: clinvar CLNREVSTAT
    :type annotation: str
    :return: 星级
    :rtype: str
    """
    star_dic = {'practice_guideline': '4', 'reviewed_by_expert_panel': '3', 'criteria_provided,_multiple_submitters,_no_conflicts': '2',
                'criteria_provided,_conflicting_interpretations': '1', 'criteria_provided,_single_submitter': '1', 'criteria_provided,_conflicting_classifications': '1',
                'no_assertion_for_the_individual_variant': '0', 'no_assertion_criteria_provided': '0', 'no_assertion_provided': '0'}
    return star_dic.get(annotation, '-') if annotation not in ['0', '1', '2', '3', '4'] else annotation


def consequence_to_function(consequence: str) -> str:
    """consequence转化为bgianno的功能
    并不是所有的都能对应,没法对应就保留原来的

    :param consequence: VEP Consequence
    :type consequence: str
    :return: bgianno Function
    :rtype: str
    """
    consequence1 = consequence.split(',')[0]
    if consequence1 == 'splice_region_variant':
        if 'start_retained_variant' in consequence:
            consequence1 = 'start_retained_variant'
        elif 'stop_retained_variant' in consequence:
            consequence1 = 'stop_retained_variant'
        elif 'synonymous_variant' in consequence:
            consequence1 ='synonymous_variant'
        elif '5_prime_UTR_variant' in consequence:
            consequence1 = '5_prime_UTR_variant'
        elif '3_prime_UTR_variant' in consequence:
            consequence1 = '3_prime_UTR_variant'
    consequence_dic = {'splice_acceptor_variant': 'splice-3', 'splice_donor_variant': 'splice-5',
                       'stop_gained': 'stop-gain', 'frameshift_variant': 'frameshift', 'stop_lost': 'stop-loss',
                       'start_lost': 'init-loss', 'inframe_insertion': 'cds-ins', 'inframe_deletion': 'cds-del',
                       'missense_variant': 'missense', 'protein_altering_variant': 'cds-indel' ,
                       'splice_donor_5th_base_variant': 'intron', 'splice_region_variant': 'intron',
                       'splice_donor_region_variant': 'intron', 'splice_polypyrimidine_tract_variant': 'intron',
                       'start_retained_variant': 'alt-start', 'stop_retained_variant': 'stop-retained',
                       'synonymous_variant': 'coding-synon', '5_prime_UTR_variant': 'utr-5',
                       '3_prime_UTR_variant': 'utr-3', 'non_coding_transcript_exon_variant': 'ncRNA',
                       'intron_variant': 'intron', 'non_coding_transcript_variant': 'ncRNA',
                       'upstream_gene_variant': 'promoter'}
    return consequence_dic.get(consequence1, consequence1)


def change_strand(strand: str) -> str:
    """改变strand写法

    :param strand: VEP STRAND 1/-1
    :type strand: str
    :return: strand +/-
    :rtype: str
    """
    strand_dic = {'1': '+', '-1': '-'}
    return strand_dic.get(strand, strand)


def get_matched_revel(score: str, revel_file: str, chrom: str, pos: str, alt: str, ensembl_transcript: str) -> str:
    """根据转录本匹配revel

    :param score: revel score
    :type score: str
    :param revel_file: revel db file
    :type revel_file: str
    :param chrom: 染色体
    :type chrom: str
    :param pos: 坐标
    :type pos: str
    :param alt: 突变碱基
    :type alt: str
    :param ensembl_transcript: ensembl转录本
    :type ensembl_transcript: str
    :return: revel score
    :rtype: str
    """
    try:
        pos = int(pos)
    except ValueError as e:
        print(e)
        return score
    ensembl = set(ensembl_transcript.split(';'))
    revel = TabixFile(revel_file)
    try:
        records = revel.fetch(chrom.replace('chr', ''), pos - 1, pos)
    except ValueError as e:
        print(e)
    else:
        for record in records:
            r = record.split('\t')
            revel_ensembl = set(r[-1].split(';'))
            revel_alt = r[4]
            if ensembl & revel_ensembl and alt == revel_alt:
                score = r[-2]
                break
    finally:
        revel.close()
    return score


def spliceai_fix(spliceai_pred: str, spliceai_snv_file: str, spliceai_indel_file: str, chrom: str, pos: str, alt: str, variant_class: str) -> str:
    """spliceai_pred修正
    """
    try:
        pos = int(pos)
    except ValueError as e:
        print(e)
        return spliceai_pred
    if variant_class == 'SNV':
        if os.path.exists(spliceai_snv_file):
            spliceai_snv = TabixFile(spliceai_snv_file)
            try:
                records = spliceai_snv.fetch(chrom.replace('chr', ''), pos - 1, pos)
            except ValueError as e:
                print(e)
            else:
                spliceai = []
                for record in records:
                    r = record.split('\t')
                    if r[1] == str(pos) and r[4] == alt:
                        spliceai.append('|'.join(r[-1].split('|')[1:]))
                if spliceai:
                    spliceai_pred = ','.join(set(spliceai))
            finally:
                spliceai_snv.close()
    else:
        if os.path.exists(spliceai_indel_file):
            spliceai_indel = TabixFile(spliceai_indel_file)
            try:
                records = spliceai_indel.fetch(chrom.replace('chr', ''), pos - 1, pos)
            except ValueError as e:
                print(e)
            else:
                spliceai = []
                for record in records:
                    r = record.split('\t')
                    if r[1] == str(pos) and r[4] == alt:
                        spliceai.append('|'.join(r[-1].split('|')[1:]))
                if spliceai:
                    spliceai_pred = ','.join(set(spliceai))
            finally:
                spliceai_indel.close()
    return spliceai_pred


def get_grantham(phgvs1: str, grantham_dic: dict) -> str:
    """grantham分值
    """
    pattern = r'^p\.([A-Z])(\d+)([A-Z])$'
    if pd.isna(phgvs1) or phgvs1 in ['-', '', '.', 'p.?']:
        grantham = '-'
    else:
        match = re.match(pattern, phgvs1)
        if match:
            ref_aa = match.group(1)  # 参考氨基酸
            alt_aa = match.group(3)  # 突变氨基酸
            grantham =  get_info(grantham_dic, f"{ref_aa}-{alt_aa}")
        else:
            grantham = '-'
    return grantham
