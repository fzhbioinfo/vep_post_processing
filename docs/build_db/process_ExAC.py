#! /usr/bin env python
import sys,os

import vcf
from vcf.parser import _Info

def get_reader(vcf_file):
    reader = vcf.Reader(filename=vcf_file)
    return reader

def get_writer(out_vcf, vcf_reader):
    vcf_reader.infos.update({'AF_EAS': _Info(id='AF_EAS', num=-1, type='Float', desc='EAS Allele Frequency, for each ALT allele, in the same order as listed', source=None, version=None, type_code=2)})
    vcf_writer = vcf.Writer(open(out_vcf, "w"), vcf_reader)
    return vcf_writer

def add_info(vcf_reader, writer):
    remaind_cols = ["Hom_EAS", "AC_Hom", "AC_EAS", "AN_EAS", "AF", "AF_EAS"]
    for record in vcf_reader:
        try:
            af_eas = float(record.INFO["AC_EAS"][0])/float(record.INFO["AN_EAS"])
            record.INFO.update({"AF_EAS": [af_eas]})
        except ZeroDivisionError as err:
            pass
        _dict = record.INFO.copy()
        for each in record.INFO.keys():
            if each not in remaind_cols:
                del _dict[each]
        record.INFO =  _dict
        writer.write_record(record)

if __name__ == '__main__':
    input_vcf = sys.argv[1]
    output_vcf = sys.argv[2]
    reader = get_reader(input_vcf)
    writer = get_writer(output_vcf, reader)
    add_info(reader, writer)
    writer.close()
