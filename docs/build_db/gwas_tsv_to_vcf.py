#! /usr/bin/env python
"""
1、根据riskAllele列提取ALT碱基(注意有rsID-?这种的，把-后面不是碱基的条目要去掉)
2、根据chromEnd列坐标从参考基因组提取REF碱基 0 base
3、vcf的header增加版本信息:2022-05-11,dbsnp:144
4、坐标位置和rsID相同但ALT不同在vcf中放不同的行
5、在vcf的条目中增加name、pubMedID、trait、genes、orOrBeta列内容: 注意坐标位置、rsID、ALT均相同的条目pubMedID、trait、orOrBeta合并(pubMedID、trait需要去重复),均用|连接,orOrBeta的最大值; vcf条目INFO中增加的信息均需跟tsv的列名一致
6、清晰规范的tsv -> vcf的python脚本
"""

import os
import re
import sys
import numpy as np
import pandas as pd
import vcf
from pyfaidx import Fasta
from vcf.model import _Record, _Substitution


transfor_dict = {
    "R": ["A", "G"],
    "Y": ["C", "T"],
    "M": ["A", "C"],
    "K": ["G", "T"],
    "S": ["G", "C"],
    "W": ["A", "T"],
    "H": ["A", "T", "C"],
    "B": ["G", "T", "C"],
    "V": ["G", "A", "C"],
    "D": ["G", "A", "T"],
    "N": ["A", "T", "C", "G"]
}

class table_data_washer(object):
    """对传入的table中的数据进行清洗,保留所需要的项"""
    def __init__(self, _df, vcf_header, ref_fa):
        self._table_df = _df
        self._header = vcf_header   #文件头的名字，只是名字不是路径
        self._ref = ref_fa       #参考基因组的路径

    def get_reader_template(self):
        header_reader = vcf.Reader(filename=self._header)
        return header_reader

    def get_fa(self):
        return Fasta(self._ref)

    @staticmethod
    def filter_indel(x):
        if re.search(r'-[ATGCRKMBDNYSWVH]{1}$', x, re.I):
            return True
        else:
            return False

    @staticmethod
    def getMultiAlt(x):
        if transfor_dict.get(x):
            return transfor_dict[x]
        else:
            return x

    def filter_chrom(self):
        """去除一些不必要的染色体条目"""
        chrom_list = ["chr" + str(x) for x in list(range(1, 22)) + ["X", "Y", "M"]]
        self._table_df = self._table_df[self._table_df.loc[:, "chrom"].isin(chrom_list)]

    def riskAllele_solution(self):
        """对riskAllele列进行处理
            1、多个值逗号分隔的先分裂
            2、处理简并碱基的问题
            3、 获取ref 碱基
        """
        self.filter_chrom()
        self._table_df = self._table_df[self._table_df.loc[:, "riskAllele"].map(self.filter_indel)]
        self._table_df.loc[:, "riskAllele"] = self._table_df.riskAllele.str.split(',')
        self._table_df = self._table_df.explode("riskAllele", ignore_index=True)
        self._table_df.loc[:, "tmpAlt"] = self._table_df.loc[:, "riskAllele"].str.split('-').str[-1].map(lambda x: x.upper())
        self._table_df.loc[:, "Alt"] = self._table_df.tmpAlt.map(self.getMultiAlt)
        self._table_df = self._table_df.explode("Alt", ignore_index=True)
        fa = self.get_fa()
        self._table_df.loc[:, "ref"] = self._table_df.apply(lambda x: str(fa.get_seq(x["chrom"], x["chromEnd"], x["chromEnd"])).upper(), axis=1)
        self._table_df = self._table_df[(self._table_df.loc[:, "Alt"]!=self._table_df.loc[:,"ref"])&(self._table_df.loc[:, "ref"]!="N")]

    @staticmethod
    def drop_dup_item(x):
        """删除dup项"""
        _arr = x.dropna().unique()
        return "|".join([str(y) for y in _arr.tolist()])

    def table_agg(self):
        self.riskAllele_solution()
        self._table_df.dropna(subset=["genes"], inplace=True)
        self._table_df = self._table_df.groupby(["chrom", "chromEnd", "Alt"]).agg({"name": "first", "ref": "first",
                                                                 "genes": self.drop_dup_item,"pubMedID": self.drop_dup_item,
                                                                 "trait": self.drop_dup_item, "orOrBeta": "max"}).reset_index()
        self._table_df = self._table_df.loc[self._table_df['orOrBeta'].notna()]

    def write_to_vcf(self, out_vcf):
        self.table_agg()
        writer = vcf.Writer(open(out_vcf, "w"), self.get_reader_template())
        for each in self._table_df.iterrows():
            _ser = each[1]
            info = {
                "name": _ser["name"], "pubMedID": _ser["pubMedID"], "orOrBeta": _ser["orOrBeta"]
            }
            record = _Record(_ser["chrom"], int(_ser["chromEnd"]),None, _ser["ref"],
                             [_Substitution(_ser["Alt"])],None,[], info, None, None)
            writer.write_record(record)


def main():
    input_table = sys.argv[1]
    vcf_header = sys.argv[2]
    ref = sys.argv[3]
    output_vcf = sys.argv[4]
    df = pd.read_csv(input_table, sep="\t")
    construct_obj = table_data_washer(df, vcf_header, ref)
    construct_obj.write_to_vcf(output_vcf)


if __name__ == '__main__':
    main()

