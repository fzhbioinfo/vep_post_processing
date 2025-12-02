"""VEP注释后处理
"""
from multiprocessing import Pool, cpu_count
from functools import partial
import sys
import os
from pyfaidx import Fasta
import pandas as pd
from .read_data import read_conf, read_vcf, read_vep_anno, read_trans_info, read_id, read_gap_c_p, read_grantham
from .mapping import get_symbol, get_var_type, consequence_to_function, change_clinvar_star, change_strand, get_info, get_matched_revel, spliceai_fix, get_grantham
from .process import get_flank_seq, get_first, get_exon_intron_id, get_func_region, get_rs_id, get_transcript_detail, cal_max_af, fix_splice_phgvs, is_null
from .unify import get_spliceai_pred, change_invaild_annotation, change_mutation_taster, change_polyphen2, change_sift
from .hgvs import get_hgvs, three_letter_aa_to_one, get_updown_stream_chgvs, get_mutation_name, chgvs_corrected, fix_hgvs


ROOT = os.path.dirname(os.path.abspath(__file__))
CONF_DIR = os.path.join(ROOT, 'config')


def is_mitochondria(location: str) -> bool:
    """是否是线粒体变异

    :param location: 位置
    :type location: str
    :return: True|False
    :rtype: bool
    """
    return True if 'M' in location else False


def process_mitochondria(dic: dict, id_symbol_dic: dict) -> dict:
    """线粒体HGVS

    :param dic: 变异信息字典
    :type dic: dict
    :param id_symbol_dic: 基因ID到基因名称的映射
    :type id_symbol_dic: dict
    :return: 变异的注释结果字典
    :rtype: dict
    """
    chrom = 'NC_012920.1'
    _, dic['cHGVS'] = get_hgvs(dic['HGVSg'])
    if 'g' in dic['cHGVS']:
        dic['cHGVS'] = dic['cHGVS'].replace('g', 'm')
    if dic['Gene'] == '-' and dic['Genes_Overlap'] != '-':
        dic['Gene'] = dic['Genes_Overlap'].split(',')[0]
    dic['Symbol'] = get_symbol(id_symbol_dic, dic['Gene'])
    dic['Feature'] = dic['Symbol']
    if dic['cHGVS'] != '-':
        dic['HGVSc'] = f'{chrom}:' + dic['cHGVS']
    dic['MutationName'] = get_mutation_name(chrom, dic['Symbol'], dic['cHGVS'], dic['pHGVS3'])
    return dic


def process_annotation(args, id_symbol_dic, trans_info_dic, id_inheritance_dic, exon_num_dic, conf_dic, refseq_ensembl_dic, revel_file, spliceai_snv_file, spliceai_indel_file, g_c_p_dic, grantham_dic, dic) -> dict:
    """注释结果处理

    :param args: 参数
    :type args: ArgumentParser
    :param id_symbol_dic: 基因ID到基因名称的映射
    :type id_symbol_dic: dict
    :param trans_info_dic: 转录本信息字典
    :type trans_info_dic: dict
    :param id_inheritance_dic: 基因ID到遗传模式的映射
    :type id_inheritance_dic: dict
    :param exon_num_dic: 转录本exon数目字典
    :type exon_num_dic: dict
    :param conf_dic: 配置文件字典
    :type conf_dic: dict
    :param dic: 变异注释信息字典
    :type dic: dict
    :return: 每条变异的注释结果字典
    :rtype: dict
    """
    fasta = Fasta(args.fa)
    # HGVS相关字段内容
    _, dic['cHGVS'] = get_hgvs(dic['HGVSc'])
    dic['Protein'], dic['pHGVS3'] = get_hgvs(dic['HGVSp'])
    # 转录本gap问题修正
    dic['cHGVS'], dic['pHGVS3'] = fix_hgvs(dic['Uploaded_variation'], dic['Feature'], dic['cHGVS'], dic['pHGVS3'], g_c_p_dic)
    # splice位点Protein的输出规范p.?
    dic['pHGVS3'] = fix_splice_phgvs(dic['pHGVS3'], dic['Consequence'], dic['Feature'])
    dic['pHGVS1'] = three_letter_aa_to_one(dic['pHGVS3'])
    # grantham分值
    dic['Grantham'] = get_grantham(dic['pHGVS1'], grantham_dic)
    dic['pHGVS'] = f'{dic["pHGVS1"]} | {dic["pHGVS3"]}' if dic['pHGVS1'] != '-' and dic['pHGVS3'] != '-' else '-'
    protein, start, end, status = get_transcript_detail(trans_info_dic, dic['Location'], dic['Feature'])
    if dic['Protein'] == '-' and protein != '-':
        dic['Protein'] = protein
    dic['MANE_status'] = status
    dic['cHGVS'] = get_updown_stream_chgvs(dic['Feature'], dic['cHGVS'], dic['Consequence'], start, end, dic['STRAND'],
                                           dic['VARIANT_CLASS'], dic['Location'], dic['REF_ALLELE'], dic['Allele'])
    dic['cHGVS'] = chgvs_corrected(dic['cHGVS'], dic['GIVEN_REF'], dic['USED_REF'])
    if dic['Feature'] != '-' and dic['cHGVS'] != '-':
        dic['HGVSc'] = dic['Feature'] + ':' + dic['cHGVS']
    dic['Symbol'] = get_symbol(id_symbol_dic, dic['Gene'])
    dic['MutationName'] = get_mutation_name(dic['Feature'], dic['Symbol'], dic['cHGVS'], dic['pHGVS3'])
    if is_mitochondria(dic['Location']):
        dic = process_mitochondria(dic, id_symbol_dic)
    # VEP直接的注释结果得到新的字段内容
    dic['VarType'] = get_var_type(dic['VARIANT_CLASS'])
    dic['Flank'] = get_flank_seq(fasta, dic['VARIANT_CLASS'], dic['Location'])
    dic['ExIn_ID'] = get_exon_intron_id(dic['EXON'], dic['INTRON'])
    dic['Exon_Num'] = get_info(exon_num_dic, dic['Feature'])
    dic['Ensembl_Transcript'] = get_info(refseq_ensembl_dic, dic['Feature'].split('.')[0])
    dic['rsID'] = get_rs_id(dic['Existing_variation'])
    dic['FuncRegion'] = get_func_region(dic['Feature'], dic['Region'])
    dic['Function'] = consequence_to_function(dic['Consequence'])
    # 修复SpliceAI plugins bug
    if is_null(dic['SpliceAI_pred']):
        chrom, pos = dic['Location'].split(':')
        dic['SpliceAI_pred'] = spliceai_fix(dic['SpliceAI_pred'], spliceai_snv_file, spliceai_indel_file, chrom, pos, dic['Allele'], dic['VARIANT_CLASS'])
    dic['SpliceAI_Pred'], dic['SpliceAI_Max_Score'] = get_spliceai_pred(dic['SpliceAI_pred'], conf_dic['spliceai_threshold'])
    dic['Polyphen2_HDIV_Pred'] = change_polyphen2(dic['Polyphen2_HDIV_pred'])
    dic['Polyphen2_HVAR_Pred'] = change_polyphen2(dic['Polyphen2_HVAR_pred'])
    # 字段内容修改
    if not is_null(dic['HGMD_PHEN']):
        dic['HGMD_PHEN'] = dic['HGMD_PHEN'].replace('%3B', ';').replace('%2C', ',').replace('_', ' ').replace('"', '')
    dic['STRAND'] = change_strand(dic['STRAND'])
    dic['ESP6500_AF'] = get_first(dic['ESP6500_AF'])
    dic['Clinvar_CLNREVSTAT'] = change_clinvar_star(dic['Clinvar_CLNREVSTAT'])
    dic['Interpro_domain'] = change_invaild_annotation(dic['Interpro_domain'])
    dic['PhyloP_Vertebrates'] = get_first(dic['PhyloP_Vertebrates'])
    dic['PhyloP_Placental_Mammals'] = get_first(dic['PhyloP_Placental_Mammals'])
    dic['SIFT_pred'] = change_sift(dic['SIFT_pred'])
    dic['MutationTaster_pred'] = change_mutation_taster(dic['MutationTaster_pred'])
    # revel
    if not args.not_matched and 'missense' in dic['Consequence'] and dic['VARIANT_CLASS'] in ['SNV'] and not is_null(dic['Ensembl_Transcript']):
        chrom, pos = dic['Location'].split(':')
        dic['REVEL'] = get_matched_revel(dic['REVEL'], revel_file, chrom, pos, dic['Allele'], dic['Ensembl_Transcript'])
    # 最大频率计算
    dic['max_af'] = cal_max_af([dic[a] for a in conf_dic['max_af_list']])
    # 遗传模式
    dic['Inheritance'] = get_info(id_inheritance_dic, dic['Gene'])
    return dic


def run(args):
    """变异注释/处理

    :param args: 输入参数
    :type args: dict|argparse.Namespace
    """
    conf_dic = read_conf(args.conf) if args.conf else read_conf(f'{CONF_DIR}/conf.yaml')
    vcf_df = read_vcf(args.vcf, args.gender, args.sample)
    vep_anno = read_vep_anno(args.vep_anno, os.path.join(ROOT, conf_dic['rename_first']))
    genome = 'GRCh38' if '38' in args.genome else 'GRCh37'
    trans_info_dic = read_trans_info(os.path.join(ROOT, conf_dic[f'trans_info_{genome}']))
    id_symbol_dic = read_id(os.path.join(ROOT, conf_dic[f'id_symbol_{genome}']))
    id_inheritance_dic = read_id(os.path.join(ROOT, conf_dic['id_inheritance']))
    exon_num_dic = read_id(os.path.join(ROOT, conf_dic[f'exon_num_{genome}']))
    revel_file = args.revel if args.revel else os.path.join(ROOT, conf_dic[f'revel_{genome}'])
    spliceai_snv_file = args.spliceai_snv if args.spliceai_snv else os.path.join(ROOT, conf_dic[f'spliceai_snv_{genome}'])
    spliceai_indel_file = args.spliceai_indel if args.spliceai_indel else os.path.join(ROOT, conf_dic[f'spliceai_indel_{genome}'])
    refseq_ensembl_dic = read_id(os.path.join(ROOT, conf_dic['refseq_ensembl']))
    g_c_p_dic = read_gap_c_p(os.path.join(ROOT, conf_dic[f'gap_c_p_{genome}'])) if f'gap_c_p_{genome}' in conf_dic else {}
    grantham_dic = read_grantham(os.path.join(ROOT, conf_dic['grantham'])) if 'grantham' in conf_dic else {}
    transcripts = pd.read_csv(args.trans, sep='\t', dtype=str, header=None)[0].tolist() if args.trans else []
    # 如果有线粒体变异, 转录本注释出来会有问题先保留线粒体
    if transcripts:
        vep_anno = vep_anno.loc[vep_anno['Feature'].isin(transcripts) | vep_anno['Location'].str.contains('M')]
    records = [row._asdict() for row in vep_anno.itertuples(False)]
    process_annotation_partial = partial(process_annotation, args, id_symbol_dic, trans_info_dic, id_inheritance_dic, exon_num_dic, conf_dic, refseq_ensembl_dic, revel_file, spliceai_snv_file, spliceai_indel_file, g_c_p_dic, grantham_dic)
    cpu_num = min(cpu_count(), args.cpu)
    with Pool(cpu_num) as pool:
        results = pool.map(process_annotation_partial, records)
    processed_df = pd.DataFrame(results)
    columns_dop = set(processed_df.columns) & set(vcf_df.columns) - {'Uploaded_variation'}
    if columns_dop:
        processed_df.drop(columns=columns_dop, inplace=True)
    # 如果变异为空, 需要有输出的header
    if vcf_df.empty or processed_df.empty:
        header = pd.read_csv(args.header, sep='\t', dtype=str)
        header_out = [row.name_in for row in header.itertuples(False) if row.output == 'yes']
        pd.DataFrame(columns=header_out).to_csv(args.out, sep='\t', index=False)
        sys.exit(0)
    df = pd.merge(vcf_df, processed_df, on='Uploaded_variation')
    # 如果有线粒体变异, 转录本会矫正成其基因名称, 可以使用转录本列表进行过滤
    if transcripts:
        df = df.loc[df['Feature'].isin(transcripts)]
    if args.header:
        header = pd.read_csv(args.header, sep='\t', dtype=str)
        header_out = [row.name_in for row in header.itertuples(False) if row.name_in in df.columns and row.output == 'yes']
        df = df[header_out]
    df.to_csv(args.out, sep='\t', index=False)


def header_rename(args):
    """表头映射

    :param args: 输入参数
    :type args: dict|argparse.Namespace
    """
    df = pd.read_csv(args.vep_anno, sep='\t', dtype=str)
    header = pd.read_csv(args.header, sep='\t', dtype=str)
    rename_dic = {row.name_in: row.name_out for row in header.itertuples(False) if row.name_in != row.name_out and row.name_in in df.columns and row.output == 'yes'}
    if rename_dic:
        df.rename(columns=rename_dic, inplace=True)
    header_out = [row.name_out for row in header.itertuples(False) if row.name_out in df.columns and row.output == 'yes']
    df[header_out].to_csv(args.out, sep='\t', index=False)
