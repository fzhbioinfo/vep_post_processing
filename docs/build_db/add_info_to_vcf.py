"""_summary_
"""
from argparse import ArgumentParser
import pandas as pd
from pysam import VariantFile


def run(args):
    """_summary_

    :param args: _description_
    :type args: _type_
    """
    vcf = VariantFile(args.vcf)
    header = vcf.header
    header.add_line(args.line)
    output = VariantFile(args.out, mode='w', header=header)
    df = pd.read_csv(args.tab, sep='\t', dtype=str)
    add_col = df.columns[-1]
    id_col = df.columns[0]
    df.index = df[df.columns[0]].tolist()
    dic = df.to_dict(orient='index')
    assert args.column in ['ID', 'INFO']
    for record in vcf:
        if args.column == 'ID':
            record_id = str(record.id)
            try:
                if pd.isna(dic[record_id][add_col]):
                    print(f'{record_id} {add_col} is {dic[record_id][add_col]}')
                else:
                    record.info[add_col] = dic[record_id][add_col]
            except KeyError:
                print(f'not find {record_id} in your input file!')
        else:
            try:
                if pd.isna(dic[str(record.info[id_col])][add_col]):
                    print(f'{dic[str(record.info[id_col])]} {add_col} is {dic[str(record.info[id_col])][add_col]}')
                else:
                    record.info[add_col] = dic[str(record.info[id_col])][add_col]
            except KeyError:
                print(f'not find {record.info[id_col]} in your input file!')
        output.write(record)
    vcf.close()
    output.close()


def main():
    """_summary_
    """
    parser = ArgumentParser()
    parser.add_argument('-i', dest='vcf', help='input vcf', required=True)
    parser.add_argument('-o', dest='out', help='output vcf', required=True)
    parser.add_argument('-c', dest='column', help='用来对应的列, ID/INFO', default='ID')
    parser.add_argument('-t', dest='tab', help='need add info tab, 第一列唯一用于对应的编号', required=True)
    parser.add_argument('-l', dest='line')
    parsed_args = parser.parse_args()
    run(parsed_args)


if __name__ == '__main__':
    main()
