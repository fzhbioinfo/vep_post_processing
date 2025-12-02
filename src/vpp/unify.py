"""改变/统一数据库中字段内容
"""
import numpy as np


def change_sift(annotation: str) -> str:
    """改变sift结果

    :param annotation: 修改dbnsfp库中SIFT_pred
    :type annotation: str
    :return: P/D/I/-
    :rtype: str
    """
    if annotation == '-':
        result = '-'
    else:
        annotation = set(annotation.split(',')) - {'.'}
        if 'D' in annotation and 'T' in annotation:
            result = 'I'
        elif 'D' in annotation:
            result = 'D'
        elif 'T' in annotation:
            result = 'P'
        elif annotation in ['I', 'P']:
            result = annotation
        else:
            result = '-'
    return result


def change_polyphen2(annotation: str) -> str:
    """改变polyphen2结果

    :param annotation: 修改dbnsfp库中Polyphen2_*_pred
    :type annotation: str
    :return: P/D/I/-
    :rtype: str
    """
    if annotation == '-':
        result = '-'
    else:
        annotation = set(annotation.split(',')) - {'.'}
        if ('D' in annotation or 'P' in annotation) and 'B' in annotation:
            result = 'I'
        elif 'D' in annotation or 'P' in annotation:
            result = 'D'
        elif 'B' in annotation:
            result = 'P'
        else:
            result = '-'
    return result


def change_mutation_taster(annotation: str) -> str:
    """改变MutationTaster结果

    :param annotation: 修改dbnsfp库中MutationTaster_pred
    :type annotation: str
    :return: P/D/I/-
    :rtype: str
    """
    if annotation == '-':
        result = '-'
    else:
        annotation = set(annotation.split(',')) - {'.'}
        if ('A' in annotation or 'D' in annotation) and ('N' in annotation or 'P' in annotation):
            result = 'I'
        elif 'A' in annotation or 'D' in annotation:
            result = 'D'
        elif 'N' in annotation or 'P' in annotation:
            result = 'P'
        elif annotation in ['I']:
            result = annotation
        else:
            result = '-'
    return result


def change_invaild_annotation(annotation: str) -> str:
    """改变无效的annotation
    .,.,.,.,.,. => -

    :param annotation: 数据库中字段内容
    :type annotation: str
    :return: 修正后的字段内容
    :rtype: str
    """
    return '-' if annotation == '-' or set(annotation.split(',')) == {'.'} else annotation


def get_spliceai_pred(spliceai: str, threshold: float) -> str:
    """获取spliceai预测结果

    :param spliceai: spliceai预测结果, ACAT1|0.00|0.00|0.01|0.00|-44|17|18|9
    :type spliceai: str
    :param threshold: 有害阈值
    :type threshold: float
    :return: P/D/-
    :rtype: str
    """
    try:
        info = [s.split('|') for s in spliceai.split(',')]
        score = np.max([max(float(i[1]), float(i[2]), float(i[3]), float(i[4])) for i in info])
        pred = 'D' if score >= threshold else 'P'
    except IndexError:
        pred, score = '-', '-'
    return pred, score
