"""_summary_
"""
from argparse import ArgumentParser
from collections import namedtuple
from interval3 import Interval
import pandas as pd


Record = namedtuple('Record', ['chromosome', 'start', 'end', 'region'])
Utr = namedtuple('Utr', ['chromosome', 'start', 'end', 'number', 'transcript'])


def check_data(df_exon: pd.DataFrame, df_cds: pd.DataFrame, transcript: str, chromosome: str):
    """_summary_

    :param df_exon: _description_
    :type df_exon: pd.DataFrame
    :param df_cds: _description_
    :type df_cds: pd.DataFrame
    :param transcript: _description_
    :type transcript: str
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    """
    if df_exon.shape[0] < df_cds.shape[0]:
        print(f'{transcript} exon num < cds num')
    if df_exon['number'].min() != 1 or df_exon['number'].max() != df_exon.shape[0]:
        raise ValueError(f'{transcript} exon number error')
    if not df_cds.empty and (df_cds['number'].min() != 1 or df_cds['number'].max() != df_cds.shape[0]):
        raise ValueError(f'{transcript} cds number error')
    if ((df_cds.empty and not transcript.startswith('NR_')) or (not df_cds.empty and transcript.startswith('NR_'))) and ('M' not in chromosome):
        raise ValueError(f'{transcript} cds info error')
    if len(df_cds['strand'].unique()) > 1 or len(df_exon['strand'].unique()) > 1:
        raise ValueError(f'{transcript} strand info error')
    if len(df_cds['gene'].unique()) > 1 or len(df_exon['gene'].unique()) > 1:
        raise ValueError(f'{transcript} gene info error')
    if len(df_cds['gene_id'].unique()) > 1 or len(df_exon['gene_id'].unique()) > 1:
        raise ValueError(f'{transcript} gene_id info error')
    if df_exon['strand'].values[0] not in ['+', '-'] or (not df_cds.empty and df_cds['strand'].values[0] not in ['+', '-']):
        raise ValueError(f'{transcript} unexpect strand info')
    if transcript.startswith('NM_') and (df_exon.empty or df_cds.empty):
        raise ValueError(f'{transcript} no exon/cds info')
    if transcript.startswith('NR_'):
        if df_exon.empty:
            raise ValueError(f'{transcript} no exon info')
        if not df_cds.empty:
            raise ValueError(f'{transcript} unexpect cds info')


def make_ncrna_region(df_region: pd.DataFrame, strand: str, prom_len: int) -> pd.DataFrame:
    """_summary_

    :param df_exon: _description_
    :type df_exon: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :param prom_len: _description_
    :type prom_len: int
    :return: _description_
    :rtype: pd.DataFrame
    """
    region_list = []
    df_region.sort_values(by='number', ascending=True, inplace=True)
    df_region.reset_index(drop=True, inplace=True)
    chromosome = df_region['chromosome'].values[0]
    transcript = df_region['transcript'].values[0]
    total_num = df_region.shape[0]
    if strand == '+':
        start_region = df_region['start'].values[0]
        end_region = df_region['end'].values[-1]
    else:
        start_region = df_region['start'].values[-1]
        end_region = df_region['end'].values[0]
    for i in range(df_region.shape[0]):
        num = df_region.loc[i, 'number']
        start = df_region.loc[i, 'start']
        end = df_region.loc[i, 'end']
        if num == 1:
            if strand == '+':
                start_prom = start - prom_len
                if start_prom <= 0:
                    start_prom = 1
                region_list.append(Record(chromosome, start_prom, start - 1, 'PROM')._asdict())
            else:
                end_prom = end + prom_len
                region_list.append(Record(chromosome, end + 1, end_prom, 'PROM')._asdict())
        if total_num == 1:
            region_list.append(Record(chromosome, start, end, f'R{num}E')._asdict())
        else:
            if num < total_num:
                region_list.append(Record(chromosome, start, end, f'R{num}')._asdict())
                if strand == '+':
                    start_next = df_region.loc[i + 1, 'start']
                    if start_next - end <= 0:
                        print(f'{transcript} num:{num} tow exon start <= end')
                    elif start_next - end == 1:
                        print(f'{transcript} num:{num} tow exon gap == 0')
                    elif start_next - end == 2:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'IR{num}')._asdict())
                        print(f'{transcript} num:{num} tow exon gap == 1')
                    elif start_next - end <= 4:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'IR{num}')._asdict())
                        print(f'{transcript} num:{num} tow exon 1 < gap <= 3')
                    elif start_next - end == 5:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'DR{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'AR{num}')._asdict())
                        print(f'{transcript} num:{num} tow exon gap == 4')
                    else:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'DR{num}')._asdict())
                        region_list.append(Record(chromosome, end + 3, start_next - 3, f'IR{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'AR{num}')._asdict())

                else:
                    end_next = df_region.loc[i + 1, 'end']
                    if start - end_next <= 0:
                        print(f'{transcript} num:{num} tow exon start <= end')
                    elif start - end_next == 1:
                        print(f'{transcript} num:{num} tow exon gap == 0')
                    elif start - end_next == 2:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'IR{num}')._asdict())
                        print(f'{transcript} num:{num} tow exon gap == 1')
                    elif start - end_next <= 4:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'IR{num}')._asdict())
                        print(f'{transcript} num:{num} tow exon 1 < gap <= 3')
                    elif start - end_next == 5:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'DR{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'AR{num}')._asdict())
                        print(f'{transcript} num:{num} tow exon gap == 4')
                    else:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'DR{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 3, start - 3, f'IR{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'AR{num}')._asdict())
            else:
                region_list.append(Record(chromosome, start, end, f'R{num}E')._asdict())
    df = pd.DataFrame(region_list)
    df['start_region'] = start_region
    df['end_region'] = end_region
    return df


def make_mrna_cds(df_region: pd.DataFrame, strand: str) -> pd.DataFrame:
    """_summary_

    :param df_region: _description_
    :type df_region: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :return: _description_
    :rtype: pd.DataFrame
    """
    region_list = []
    df_region.sort_values(by='number', ascending=True, inplace=True)
    df_region.reset_index(drop=True, inplace=True)
    chromosome = df_region['chromosome'].values[0]
    transcript = df_region['transcript'].values[0]
    total_num = df_region.shape[0]
    for i in range(df_region.shape[0]):
        num = df_region.loc[i, 'number']
        start = df_region.loc[i, 'start']
        end = df_region.loc[i, 'end']
        if total_num == 1:
            region_list.append(Record(chromosome, start, end, f'C{num}E')._asdict())
        else:
            if num < total_num:
                region_list.append(Record(chromosome, start, end, f'C{num}')._asdict())
                if strand == '+':
                    start_next = df_region.loc[i + 1, 'start']
                    if start_next - end <= 0:
                        print(f'{transcript} num:{num} tow cds start <= end')
                    elif start_next - end == 1:
                        print(f'{transcript} num:{num} tow cds gap == 0')
                    elif start_next - end == 2:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'IC{num}')._asdict())
                        print(f'{transcript} num:{num} tow cds gap == 1')
                    elif start_next - end <= 4:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'IC{num}')._asdict())
                        print(f'{transcript} num:{num} tow cds 1 < gap <= 3')
                    elif start_next - end == 5:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'DC{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'AC{num}')._asdict())
                        print(f'{transcript} num:{num} tow cds gap == 4')
                    else:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'DC{num}')._asdict())
                        region_list.append(Record(chromosome, end + 3, start_next - 3, f'IC{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'AC{num}')._asdict())
                else:
                    end_next = df_region.loc[i + 1, 'end']
                    if start - end_next <= 0:
                        print(f'{transcript} num:{num} tow cds start <= end')
                    elif start - end_next == 1:
                        print(f'{transcript} num:{num} tow cds gap == 0')
                    elif start - end_next == 2:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'IC{num}')._asdict())
                        print(f'{transcript} num:{num} tow cds gap == 1')
                    elif start - end_next <= 4:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'IC{num}')._asdict())
                        print(f'{transcript} num:{num} tow cds 1 < gap <= 3')
                    elif start - end_next == 5:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'DC{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'AC{num}')._asdict())
                        print(f'{transcript} num:{num} tow cds gap == 4')
                    else:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'DC{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 3, start - 3, f'IC{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'AC{num}')._asdict())
            else:
                region_list.append(Record(chromosome, start, end, f'C{num}E')._asdict())
    return pd.DataFrame(region_list)


def make_mrna_utr5(df_region: pd.DataFrame, strand: str):
    """_summary_

    :param df_region: _description_
    :type df_region: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :return: _description_
    :rtype: _type_
    """
    region_list = []
    df_region.sort_values(by='number', ascending=True, inplace=True)
    df_region.reset_index(drop=True, inplace=True)
    chromosome = df_region['chromosome'].values[0]
    transcript = df_region['transcript'].values[0]
    total_num = df_region.shape[0]
    for i in range(df_region.shape[0]):
        num = df_region.loc[i, 'number']
        start = df_region.loc[i, 'start']
        end = df_region.loc[i, 'end']
        if total_num == 1:
            region_list.append(Record(chromosome, start, end, f'5U{num}E')._asdict())
        else:
            if num < total_num:
                region_list.append(Record(chromosome, start, end, f'5U{num}')._asdict())
                if strand == '+':
                    end_next = df_region.loc[i + 1, 'end']
                    if start - end_next <= 0:
                        print(f'{transcript} num:{num} tow utr5 start <= end')
                    elif start - end_next == 1:
                        print(f'{transcript} num:{num} tow utr5 gap == 0')
                    elif start - end_next == 2:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'I5U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr5 gap == 1')
                    elif start - end_next <= 4:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'I5U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr5 1 < gap <= 3')
                    elif start - end_next == 5:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'A5U{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'D5U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr5 gap == 4')
                    else:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'A5U{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 3, start - 3, f'I5U{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'D5U{num}')._asdict())
                else:
                    start_next = df_region.loc[i + 1, 'start']
                    if start_next - end <= 0:
                        print(f'{transcript} num:{num} tow utr5 start <= end')
                    elif start_next - end == 1:
                        print(f'{transcript} num:{num} tow utr5 gap == 0')
                    elif start_next - end == 2:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'I5U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr5 gap == 1')
                    elif start_next - end <= 4:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'I5U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr5 1 < gap <= 3')
                    elif start_next - end == 5:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'A5U{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'D5U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr5 gap == 4')
                    else:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'A5U{num}')._asdict())
                        region_list.append(Record(chromosome, end + 3, start_next - 3, f'I5U{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'D5U{num}')._asdict())
            else:
                region_list.append(Record(chromosome, start, end, f'5U{num}E')._asdict())
    return pd.DataFrame(region_list)


def make_mrna_utr3(df_region: pd.DataFrame, strand: str):
    """_summary_

    :param df_region: _description_
    :type df_region: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :return: _description_
    :rtype: _type_
    """
    region_list = []
    df_region.sort_values(by='number', ascending=True, inplace=True)
    df_region.reset_index(drop=True, inplace=True)
    chromosome = df_region['chromosome'].values[0]
    transcript = df_region['transcript'].values[0]
    total_num = df_region.shape[0]
    for i in range(df_region.shape[0]):
        num = df_region.loc[i, 'number']
        start = df_region.loc[i, 'start']
        end = df_region.loc[i, 'end']
        if total_num == 1:
            region_list.append(Record(chromosome, start, end, f'3U{num}E')._asdict())
        else:
            if num < total_num:
                region_list.append(Record(chromosome, start, end, f'3U{num}')._asdict())
                if strand == '+':
                    start_next = df_region.loc[i + 1, 'start']
                    if start_next - end <= 0:
                        print(f'{transcript} num:{num} tow utr3 start <= end')
                    elif start_next - end == 1:
                        print(f'{transcript} num:{num} tow utr3 gap == 0')
                    elif start_next - end == 2:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'I3U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr3 gap == 1')
                    elif start_next - end <= 4:
                        region_list.append(Record(chromosome, end + 1, start_next - 1, f'I3U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr3 1 < gap <= 3')
                    elif start_next - end == 5:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'D3U{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'A3U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr3 gap == 4')
                    else:
                        region_list.append(Record(chromosome, end + 1, end + 2, f'D3U{num}')._asdict())
                        region_list.append(Record(chromosome, end + 3, start_next - 3, f'I3U{num}')._asdict())
                        region_list.append(Record(chromosome, start_next - 2, start_next - 1, f'A3U{num}')._asdict())
                else:
                    end_next = df_region.loc[i + 1, 'end']
                    if start - end_next <= 0:
                        print(f'{transcript} num:{num} tow utr3 start <= end')
                    elif start - end_next == 1:
                        print(f'{transcript} num:{num} tow utr3 gap == 0')
                    elif start - end_next == 2:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'I3U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr3 gap == 1')
                    elif start - end_next <= 4:
                        region_list.append(Record(chromosome, end_next + 1, start - 1, f'I3U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr3 1 < gap <= 3')
                    elif start - end_next == 5:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'D3U{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'A3U{num}')._asdict())
                        print(f'{transcript} num:{num} tow utr3 gap == 4')
                    else:
                        region_list.append(Record(chromosome, start - 2, start - 1, f'D3U{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 3, start - 3, f'I3U{num}')._asdict())
                        region_list.append(Record(chromosome, end_next + 1, end_next + 2, f'A3U{num}')._asdict())
            else:
                region_list.append(Record(chromosome, start, end, f'3U{num}E')._asdict())
    return pd.DataFrame(region_list)


def get_utr5_info(df_exon: pd.DataFrame, strand: str, start_cds: int, end_cds: int) -> pd.DataFrame:
    """_summary_

    :param df_exon: _description_
    :type df_exon: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :param start_cds: _description_
    :type start_cds: int
    :param end_cds: _description_
    :type end_cds: int
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :return: _description_
    :rtype: pd.DataFrame
    """
    region_list = []
    columns = ['chromosome', 'start', 'end', 'number']
    transcript = df_exon['transcript'].values[0]
    chromosome = df_exon['chromosome'].values[0]
    df_utr5 = pd.DataFrame(columns=columns)
    cds_range = Interval(start_cds, end_cds)
    if strand == '+':
        start_exon = df_exon['start'].values[0]
        end_exon = df_exon['end'].values[-1]
        exon_range = Interval(start_exon, end_exon)
        if cds_range not in exon_range:
            raise ValueError(f'{transcript} cds start out of exon')
        elif start_cds == start_exon:
            print(f'{transcript} without utr5')
        else:
            df_location = df_exon.loc[(df_exon['start'] < start_cds) & (df_exon['end'] >= start_cds)]
            df_location_ = df_exon.loc[df_exon['start'] == start_cds]
            if not df_location_.empty:
                num = df_location_['number'].values[0] - 1
                for i in range(num):
                    df_num = df_exon.loc[df_exon['number'] == i + 1]
                    start_utr = df_num['start'].values[0]
                    end_utr = df_num['end'].values[0]
                    region_list.append(Utr(chromosome, start_utr, end_utr, num - i, transcript)._asdict())
            else:
                if df_location.shape[0] != 1:
                    raise ValueError(f'{transcript} unexpect exon_cds info')
                num = df_location['number'].values[0]
                for i in range(num):
                    df_num = df_exon.loc[df_exon['number'] == i + 1]
                    start_utr = df_num['start'].values[0]
                    if i + 1 != num:
                        end_utr = df_num['end'].values[0]
                    else:
                        end_utr = start_cds - 1
                    region_list.append(Utr(chromosome, start_utr, end_utr, num - i, transcript)._asdict())
            df_utr5 = pd.DataFrame(region_list)
    else:
        start_exon = df_exon['start'].values[-1]
        end_exon = df_exon['end'].values[0]
        exon_range = Interval(start_exon, end_exon)
        if cds_range not in exon_range:
            raise ValueError(f'{transcript} cds start out of exon')
        elif end_cds == end_exon:
            print(f'{transcript} without utr5')
        else:
            df_location = df_exon.loc[(df_exon['start'] <= end_cds) & (df_exon['end'] > end_cds)]
            df_location_ = df_exon.loc[df_exon['end'] == end_cds]
            if not df_location_.empty:
                num = df_location_['number'].values[0] - 1
                for i in range(num):
                    df_num = df_exon.loc[df_exon['number'] == i + 1]
                    end_utr = df_num['end'].values[0]
                    start_utr = df_num['start'].values[0]
                    region_list.append(Utr(chromosome, start_utr, end_utr, num - i, transcript)._asdict())
            else:
                if df_location.shape[0] != 1:
                    raise ValueError(f'{transcript} unexpect exon_cds info')
                num = df_location['number'].values[0]
                for i in range(num):
                    df_num = df_exon.loc[df_exon['number'] == i + 1]
                    end_utr = df_num['end'].values[0]
                    if i + 1 != num:
                        start_utr = df_num['start'].values[0]
                    else:
                        start_utr = end_cds + 1
                    region_list.append(Utr(chromosome, start_utr, end_utr, num - i, transcript)._asdict())
            df_utr5 = pd.DataFrame(region_list)
    return df_utr5


def get_utr3_info(df_exon: pd.DataFrame, strand: str, start_cds: int, end_cds: int) -> pd.DataFrame:
    """_summary_

    :param df_exon: _description_
    :type df_exon: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :param start_cds: _description_
    :type start_cds: int
    :param end_cds: _description_
    :type end_cds: int
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :raises ValueError: _description_
    :return: _description_
    :rtype: pd.DataFrame
    """
    region_list = []
    columns = ['chromosome', 'start', 'end', 'number']
    transcript = df_exon['transcript'].values[0]
    chromosome = df_exon['chromosome'].values[0]
    total_num = df_exon.shape[0]
    df_utr3 = pd.DataFrame(columns=columns)
    cds_range = Interval(start_cds, end_cds)
    if strand == '+':
        start_exon = df_exon['start'].values[0]
        end_exon = df_exon['end'].values[-1]
        exon_range = Interval(start_exon, end_exon)
        if cds_range not in exon_range:
            raise ValueError(f'{transcript} cds start out of exon')
        elif end_cds == end_exon:
            print(f'{transcript} without utr3')
        else:
            df_location = df_exon.loc[(df_exon['start'] <= end_cds) & (df_exon['end'] > end_cds)]
            df_location_ = df_exon.loc[df_exon['end'] == end_cds]
            if not df_location_.empty:
                num = df_location_['number'].values[0] + 1
                for i in range(total_num - num + 1):
                    df_num = df_exon.loc[df_exon['number'] == i + num]
                    end_utr = df_num['end'].values[0]
                    start_utr = df_num['start'].values[0]
                    region_list.append(Utr(chromosome, start_utr, end_utr, i + 1, transcript)._asdict())
            else:
                if df_location.shape[0] != 1:
                    raise ValueError(f'{transcript} unexpect exon_cds info')
                num = df_location['number'].values[0]
                for i in range(total_num - num + 1):
                    df_num = df_exon.loc[df_exon['number'] == i + num]
                    end_utr = df_num['end'].values[0]
                    if i == 0:
                        start_utr = end_cds + 1
                    else:
                        start_utr = df_num['start'].values[0]
                    region_list.append(Utr(chromosome, start_utr, end_utr, i + 1, transcript)._asdict())
            df_utr3 = pd.DataFrame(region_list)
    else:
        start_exon = df_exon['start'].values[-1]
        end_exon = df_exon['end'].values[0]
        exon_range = Interval(start_exon, end_exon)
        if cds_range not in exon_range:
            raise ValueError(f'{transcript} cds start out of exon')
        elif start_cds == start_exon:
            print(f'{transcript} without utr3')
        else:
            df_location = df_exon.loc[(df_exon['start'] < start_cds) & (df_exon['end'] >= start_cds)]
            df_location_ = df_exon.loc[df_exon['start'] == start_cds]
            if not df_location_.empty:
                num = df_location_['number'].values[0] + 1
                for i in range(total_num - num + 1):
                    df_num = df_exon.loc[df_exon['number'] == i + num]
                    start_utr = df_num['start'].values[0]
                    end_utr = df_num['end'].values[0]
                    region_list.append(Utr(chromosome, start_utr, end_utr, i + 1, transcript)._asdict())
            else:
                if df_location.shape[0] != 1:
                    raise ValueError(f'{transcript} unexpect exon_cds info')
                num = df_location['number'].values[0]
                for i in range(total_num - num + 1):
                    df_num = df_exon.loc[df_exon['number'] == i + num]
                    start_utr = df_num['start'].values[0]
                    if i == 0:
                        end_utr = start_cds - 1
                    else:
                        end_utr = df_num['end'].values[0]
                    region_list.append(Utr(chromosome, start_utr, end_utr, i + 1, transcript)._asdict())
            df_utr3 = pd.DataFrame(region_list)
    return df_utr3


def make_mrna_region(df_exon: pd.DataFrame, df_cds: pd.DataFrame, strand: str, prom_len: int) -> pd.DataFrame:
    """_summary_

    :param df_exon: _description_
    :type df_exon: pd.DataFrame
    :param df_cds: _description_
    :type df_cds: pd.DataFrame
    :param strand: _description_
    :type strand: str
    :param prom_len: _description_
    :type prom_len: int
    :return: _description_
    :rtype: pd.DataFrame
    """
    region_list = []
    df_list = []
    df_exon.sort_values(by='number', ascending=True, inplace=True)
    df_exon.reset_index(drop=True, inplace=True)
    df_cds.sort_values(by='number', ascending=True, inplace=True)
    df_cds.reset_index(drop=True, inplace=True)
    df_list.append(make_mrna_cds(df_cds, strand))
    chromosome = df_exon['chromosome'].values[0]
    if strand == '+':
        start_exon = df_exon['start'].values[0]
        start_prom = start_exon - prom_len
        if start_prom <= 0:
            start_prom = 1
        region_list.append(Record(chromosome, start_prom, start_exon - 1, 'PROM'))
        start_cds = df_cds['start'].values[0]
        end_cds = df_cds['end'].values[-1]
    else:
        start_exon = df_exon['end'].values[0]
        start_prom = start_exon + prom_len
        region_list.append(Record(chromosome, start_exon + 1, start_prom, 'PROM'))
        start_cds = df_cds['start'].values[-1]
        end_cds = df_cds['end'].values[0]
    df_utr5 = get_utr5_info(df_exon, strand, start_cds, end_cds)
    df_utr3 = get_utr3_info(df_exon, strand, start_cds, end_cds)
    if not df_utr5.empty:
        df_list.append(make_mrna_utr5(df_utr5, strand))
    if not df_utr3.empty:
        df_list.append(make_mrna_utr3(df_utr3, strand))
    df_list.append(pd.DataFrame(region_list))
    df = pd.concat(df_list, axis=0)
    df['start_region'] = start_cds
    df['end_region'] = end_cds
    return df


def run(args):
    """_summary_

    :param args: _description_
    :type args: _type_
    :raises ValueError: _description_
    """
    transcripts = pd.read_csv(args.tran, sep='\t', header=None, names=['chromosome', 'transcript']).drop_duplicates()
    if args.chromosome:
        transcripts = transcripts.loc[transcripts['chromosome'] == args.chromosome]
    exon_cds = pd.read_csv(args.exon_cds, sep='\t')
    region_list = []
    for row in transcripts.itertuples(False):
        df = exon_cds.loc[(exon_cds['chromosome'] == row.chromosome) & (exon_cds['transcript'] == row.transcript)]
        df_exon = df.loc[df['type'] == 'exon'].copy()
        df_cds = df.loc[df['type'] == 'CDS'].copy()
        if row.chromosome == 'chrM':
            if df_exon.empty and not df_cds.empty:
                df_exon = df_cds.copy()
        else:
            if not df_exon.empty and df_cds.empty and row.transcript.startswith('NM_'):
                df_cds = df_exon.copy()
                print(f'{row.transcript} without cds')
        check_data(df_exon, df_cds, row.transcript, row.chromosome)
        protein = df_cds['ID'].tolist()[0].replace('cds-', '').split('-')[0] if df_cds['ID'].str.startswith('cds-').sum() > 0 else '-'
        strand = df_exon['strand'].values[0]
        gene = df_exon['gene'].values[0]
        gene_id = df_exon['gene_id'].values[0]
        if row.transcript.startswith('NR_'):
            df_region = make_ncrna_region(df_exon, strand, args.prom_len)
        elif row.transcript.startswith('NM_'):
            df_region = make_mrna_region(df_exon, df_cds, strand, args.prom_len)
        elif row.chromosome == 'chrM' and protein != '-':
            df_region = make_mrna_region(df_exon, df_cds, strand, args.prom_len)
        elif row.chromosome == 'chrM' and protein == '-':
            df_region = make_ncrna_region(df_exon, strand, args.prom_len)
        else:
            raise ValueError(f'unexpect {row.transcript}')
        df_region['transcript'] = row.transcript
        df_region['gene'] = gene
        df_region['gene_id'] = gene_id
        df_region['strand'] = strand
        df_region['protein'] = protein
        region_list.append(df_region)
    df_out = pd.concat(region_list, axis=0)
    df_out['start'] = df_out['start'] - 1
    df_out.sort_values(by=['chromosome', 'start', 'end'], inplace=True)
    df_check = df_out.loc[df_out['start'] >= df_out['end']]
    if df_check.shape[0] > 0:
        print(df_check['transcript'].unique())
        raise ValueError('these transcripts coordinate error: start >= end')
    df_out.to_csv(args.out, sep='\t', index=False)


def main():
    """_summary_
    """
    parser = ArgumentParser()
    parser.add_argument('-exon_cds', help='exon cds info', required=True)
    parser.add_argument('-tran', help='transcript list', required=True)
    parser.add_argument('-out', help='output file', required=True)
    parser.add_argument('-prom_len', help='promoter lenght', type=int, default=5000)
    parser.add_argument('-chromosome', help='select chromosome to run')
    parsed_args = parser.parse_args()
    run(parsed_args)


if __name__ == '__main__':
    main()
