#!/bin/bash
set -euo pipefail

# GRCh37/GRCh38
genome_version=$1
# 20240107
clinvar_version=$2
# download path
work_dir=$3
# VEP path
vep_dir=$4

vcf=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_${genome_version}/clinvar_${clinvar_version}.vcf.gz
mkdir -p $work_dir
cd $work_dir
wget $vcf
wget $vcf.tbi
wget $vcf.md5

md5_provide=`cut -f1 -d ' ' $work_dir/clinvar_${clinvar_version}.vcf.gz.md5`
md5_cal=`md5sum $work_dir/clinvar_${clinvar_version}.vcf.gz | cut -f1 -d ' '`
echo "下载的clinvar_${clinvar_version}.vcf.gz的md5: $md5_provide"
echo "计算的clinvar_${clinvar_version}.vcf.gz的md5: $md5_cal"

if [ $md5_provide != $md5_cal ];then
    echo "md5 不一致"
    exit 1
else
    touch $work_dir/clinvar_${clinvar_version}.vcf.gz.complete
fi
cp -f $work_dir/clinvar_${clinvar_version}.vcf.gz $work_dir/clinvar.vcf.gz
cp -f $work_dir/clinvar_${clinvar_version}.vcf.gz.tbi $work_dir/clinvar.vcf.gz.tbi
cp -f $work_dir/clinvar_${clinvar_version}.vcf.gz.md5 $work_dir/clinvar.vcf.gz.md5

# VEP 数据库构建
mkdir -p $vep_dir
zgrep ^# $work_dir/clinvar.vcf.gz > $vep_dir/clinvar.vcf
zgrep -v ^# $work_dir/clinvar.vcf.gz | awk '{print "chr"$0}' | sed 's/^chrMT/chrM/g' | awk '$1 ~ /^(chr[0-9XYM]+)$/ {print}' >> $vep_dir/clinvar.vcf
bgzip -f $vep_dir/clinvar.vcf
tabix -f -p vcf $vep_dir/clinvar.vcf.gz
md5sum $vep_dir/clinvar.vcf.gz > $vep_dir/clinvar.vcf.gz.md5

