"""HGVS处理
"""
Amino_Acid_Abbr = {'Ala': 'A', 'Cys': 'C', 'Asp': 'D', 'Glu': 'E', 'Phe': 'F', 'Gly': 'G', 'His': 'H', 'Ile': 'I', 'Lys': 'K', 'Leu': 'L',
                   'Met': 'M', 'Asn': 'N', 'Pro': 'P', 'Gln': 'Q', 'Arg': 'R', 'Ser': 'S', 'Thr': 'T', 'Sec': 'U', 'Val': 'V', 'Trp': 'W',
                   'Tyr': 'Y', 'Ter': '*'}


Complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A',
              'a': 'T', 'c': 'G', 'g': 'C', 't': 'A',
              'n': 'N', 'N': 'N'}


def three_letter_aa_to_one(phgvs: str) -> str:
    """phgvs三个字母转为一字母

    :param phgvs: pHGVS3, p.Ser218Ter
    :type phgvs: str
    :return: pHGVS1, p.S218*
    :rtype: str
    """
    if phgvs == '-':
        return '-'
    else:
        for j in [i for i in Amino_Acid_Abbr if i in phgvs]:
            phgvs = phgvs.replace(j, Amino_Acid_Abbr[j])
        return phgvs


def reverse_complement(dna: str) -> str:
    """DNA序列反向互补

    :param dna: dna序列
    :type dna: str
    :return: 反向互补序列
    :rtype: str
    """
    return dna.upper().translate(dna.maketrans('ATCG', 'TAGC'))[::-1]


def get_hgvs(hgvs: str):
    """hgvs前缀和后缀提取

    :param hgvs: VEP HGVSc/HGVSp
    :type hgvs: str
    :return: hgvs前缀和后缀
    :rtype: tuple
    """
    if hgvs == '-':
        hgvs_prefix, hgvs_suffix = '-', '-'
    else:
        hgvs_prefix, hgvs_suffix = hgvs.split(':')
    return hgvs_prefix, hgvs_suffix


def get_mutation_name(transcript: str, gene: str, chgvs: str, phgvs: str) -> str:
    """突变名称提取

    :param transcript: 转录本
    :type transcript: str
    :param gene: 基因名称
    :type gene: str
    :param chgvs: cHGVS
    :type chgvs: str
    :param phgvs: pHGVS
    :type phgvs: str
    :return: 突变名称
    :rtype: str
    """
    if transcript != '-' and gene != '-' and chgvs != '-':
        if phgvs != '-':
            mutation_name = f'{transcript}({gene}): {chgvs} ({phgvs})'
        else:
            mutation_name = f'{transcript}({gene}): {chgvs}'
    else:
        mutation_name = '-'
    return mutation_name


def chgvs_corrected(hgvs: str, given_ref: str, used_ref: str) -> str:
    """转录本与参考序列差异的chgvs修正

    :param hgvs: cHGVS
    :type hgvs: str
    :param given_ref: 提供的REF, VEP GIVEN_REF
    :type given_ref: str
    :param used_ref: 使用的REF, VEP USED_REF
    :type used_ref: str
    :return: 修正后的cHGVS
    :rtype: str
    """
    if used_ref != given_ref and used_ref in ['A', 'T', 'C', 'G'] and given_ref in ['A', 'T', 'C', 'G'] and hgvs != '-':
        change = f'{given_ref}>{used_ref}'
        if change in hgvs:
            hgvs = hgvs.replace(change, '=')
        else:
            hgvs = hgvs.replace(f'{Complement[given_ref]}>{Complement[used_ref]}', '=')
    return hgvs


def get_updown_stream_chgvs(transcript: str, hgvs: str, consequence: str, cds_start: str, cds_end: str, strand: str, variant_class: str, location: str, ref: str, alt: str) -> str:
    """分析上游/下游变异的chgvs

    :param transcript: 转录本
    :type transcript: str
    :param hgvs: cHGVS
    :type hgvs: str
    :param consequence: VEP Consequence
    :type consequence: str
    :param cds_start: cds/exon起始坐标
    :type cds_start: str
    :param cds_end: cds/exon终止坐标
    :type cds_end: str
    :param strand: VEP STRAND
    :type strand: str
    :param variant_class: VEP VARIANT_CLASS
    :type variant_class: str
    :param location: VEP Location
    :type location: str
    :param ref: VEP REF_ALLELE
    :type ref: str
    :param alt: VEP Allele
    :type alt: str
    :return: cHGVS
    :rtype: str
    """
    if 'stream' in consequence and transcript != '-' and hgvs == '-' and cds_start != '-' and strand != '-':
        rna = 'c' if transcript.startswith('NM_') else 'n'
        pos = [int(i) for i in location.split(':')[-1].split('-')]
        cds_start = int(cds_start)
        cds_end = int(cds_end)
        if strand in ['1', '+']:
            if 'upstream' in consequence:
                prefix = '-'
                distance = [f'{prefix}{cds_start - i}' for i in pos]
            else:
                prefix = '*'
                distance = [f'{prefix}{i - cds_end}' for i in pos]
        else:
            if 'upstream' in consequence:
                prefix = '-'
                distance = [f'{prefix}{i - cds_end}' for i in pos][::-1]
            else:
                prefix = '*'
                distance = [f'{prefix}{cds_start - i}' for i in pos][::-1]
        if variant_class == 'SNV':
            hgvs = f'{rna}.{distance[0]}{ref}>{alt}' if strand == '1' else f'{rna}.{distance[0]}{Complement[ref]}>{Complement[alt]}'
        elif variant_class == 'deletion':
            hgvs = f'{rna}.{"_".join(distance)}del'
        elif variant_class == 'insertion':
            hgvs = f'{rna}.{"_".join(distance)}ins{alt}' if strand == '1' else f'{rna}.{"_".join(distance)}ins{reverse_complement(alt)}'
        elif variant_class in ['indel', 'substitution']:
            hgvs = f'{rna}.{"_".join(distance)}delins{alt}' if strand == '1' else f'{rna}.{"_".join(distance)}delins{reverse_complement(alt)}'
    return hgvs


def fix_hgvs(uploaded_variation: str, transcript: str, chgvs: str, phgvs: str, dic: dict):
    """修复hgvs
    """
    if f'{uploaded_variation}_{transcript}' in dic:
        chgvs, phgvs = dic[f'{uploaded_variation}_{transcript}']['cHGVS'], dic[f'{uploaded_variation}_{transcript}']['pHGVS3']
    return chgvs, phgvs
