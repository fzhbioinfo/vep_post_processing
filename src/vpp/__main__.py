"""VEP注释后处理
"""
from argparse import ArgumentParser
from .utils import run, header_rename


def main():
    """参数解析
    """
    parser = ArgumentParser()
    parser.add_argument('mode', help='anno(vep注释字段后处理)/rename(表头映射)模式', choices=['anno', 'rename'])
    parser.add_argument('-cpu', help='cpu核心数目', default=1, type=int)
    parser.add_argument('-conf', help='config文件,不指定则使用默认的config/conf.yaml')
    parser.add_argument('-out', help='输出文件', required=True)
    parser.add_argument('-vcf', help='bcftools norm多碱基split后的vcf文件,且ID列必须为".",gz后缀且有tbi索引')
    parser.add_argument('-sample', help='样本编号')
    parser.add_argument('-gender', help='性别', default='F')
    parser.add_argument('-fa', help='参考基因组fasta文件,必须和vcf中染色体名称一致')
    parser.add_argument('-genome', help='基因组版本,19/38/37/hg19/hg38/GRCh37/GRCh38', default='GRCh37', type=str)
    parser.add_argument('-vep_anno', help='vep注释或vpp处理后的结果文件', required=True)
    parser.add_argument('-trans', help='过滤转录本列表,不指定则不进行转录本过滤')
    parser.add_argument('-header', help='输出的列名或vep注释的列转成bgianno/其他,output列控制是否输出(只会输出输入中存在的字段),anno模式输出name_in字段,rename模式输出name_out字段')
    parser.add_argument('-revel', help='revel db file path')
    parser.add_argument('-not_matched', help='revel是否匹配转录本', action='store_true')
    parser.add_argument('-spliceai_snv', help='spliceai snv db file path')
    parser.add_argument('-spliceai_indel', help='spliceai indel db file path')
    parsed_args = parser.parse_args()
    if parsed_args.mode == 'anno':
        run(parsed_args)
    elif parsed_args.mode == 'rename':
        header_rename(parsed_args)


if __name__ == '__main__':
    main()
