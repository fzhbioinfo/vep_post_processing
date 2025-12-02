#! /usr/bin/env python
import sys, os

import vcf
from vcf.parser import _Info

def get_reader(vcf_file):
    reader = vcf.Reader(filename=vcf_file)
    return reader

def get_writer(out_vcf, vcf_reader):
    vcf_reader.infos.update({'EA_AF': _Info(id='EA_AF', num=None, type='String', desc='Minor Allele Frequency in percent in the order of EA', source=None, version=None, type_code=1)})
    vcf_reader.infos.update({'AA_AF': _Info(id='AA_AF', num=None, type='String', desc='Minor Allele Frequency in percent in the order of AA', source=None, version=None, type_code=1)})
    vcf_reader.infos.update({'AF': _Info(id='AF', num=None, type='String', desc='Minor Allele Frequency in percent in the order of All', source=None, version=None, type_code=1)})
    vcf_writer = vcf.Writer(open(out_vcf, "w"), vcf_reader)
    return vcf_writer

def add_info(vcf_reader, writer):
    for record in vcf_reader:
        MAF = record.INFO['MAF']
        record.INFO.update({'EA_AF' : float(str(MAF[0]))/100})
        record.INFO.update({'AA_AF' : float(str(MAF[1]))/100})
        record.INFO.update({'AF' : float(str(MAF[2]))/100})
        writer.write_record(record)

if __name__ == '__main__':
    input_vcf = sys.argv[1]
    output_vcf = sys.argv[2]
    reader = get_reader(input_vcf)
    writer = get_writer(output_vcf, reader)
    add_info(reader, writer)
    writer.close()
