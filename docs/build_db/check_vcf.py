"""检查vcf INFO格式
"""
import sys
from pysam import VariantFile


def main():
    """_summary_
    """
    vcf_file = sys.argv[1]
    vcf = VariantFile(vcf_file)
    for record in vcf:
        try:
            info = f'{record.chrom}:{record.pos} {record.id}'
        except Exception as err:
            print(err)
    vcf.close()


if __name__ == '__main__':
    main()
