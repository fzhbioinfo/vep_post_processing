# VEP 注释
## 注意
+ 输入的vcf中线粒体名称要统一成chrM与参考基因组序列中的名称需保持一致
+ 输入的vcf需要进行标准化和多个allele拆分, 使用bcftools norm -m- ，软件版本bcftools >= 1.11
## 使用方法
### 数据库内容注释支持vcf、bed、bigwig等格式
### 输入文件为vcf格式
### genome为 GRCh37或GRCh38
file_in=$1

file_out=$2

dir_cache=$3

dir_plugins=$4

ref=$5

genome=$6

dbNSFP=dbNSFP4.4a

condel=$dir_plugins/config/Condel/config

singularity exec vep.sif vep \

    --cache --offline --force_overwrite --tab --show_ref_allele --variant_class --biotype --af_1kg --check_existing \
    --hgvs --hgvsg --refseq --exclude_predicted --no_escape --use_transcript_ref --numbers --total_length \
    --buffer_size 10000 --fork 15 --format vcf \
    --fasta $ref --dir_cache $dir_cache --dir_plugins $dir_plugins -i $file_in -o $file_out --assembly $genome \
    --bam $dir_cache/knownrefseq_alns.bam \
    --plugin HGVSIntronOffset \
    --plugin AlphaMissense,file=$dir_cache/AlphaMissense.tsv.gz \
    --plugin dbNSFP,$dir_cache/$dbNSFP.gz,Interpro_domain,SIFT_pred,Polyphen2_HDIV_pred,Polyphen2_HVAR_pred,MutationTaster_pred,GERP++_RS \
    --plugin dbscSNV,$dir_cache/dbscSNV.txt.gz \
    --plugin REVEL,file=$dir_cache/revel.tsv.gz,no_match=1 \
    --plugin SpliceAI,snv=$dir_cache/spliceai.snv.vcf.gz,indel=$dir_cache/spliceai.indel.vcf.gz \
    --plugin Condel,$condel,p \
    --custom file=$dir_cache/clinvar.vcf.gz,short_name=Clinvar,format=vcf,type=exact,fields=ALLELEID%CLNSIG%CLNREVSTAT%CLNSIGCONF \
    --custom file=$dir_cache/ESP6500SI.vcf.gz,short_name=ESP6500,format=vcf,type=exact,fields=AF \
    --custom file=$dir_cache/ExAC.vcf.gz,short_name=ExAC,format=vcf,type=exact,fields=Hom_EAS%AF_EAS%AC_Hom%AF \
    --custom file=$dir_cache/gnomad.vcf.gz,short_name=GnomAD,format=vcf,type=exact,fields=nhomalt_eas%nhomalt_eas_male%AF_eas%nhomalt%nhomalt_male%AF%age_hist_het_bin_freq%age_hist_hom_bin_freq \
    --custom file=$dir_cache/gwasCatalog.vcf.gz,short_name=gwasCatalog,format=vcf,type=exact,fields=orOrBeta \
    --custom file=$dir_cache/hgmd.vcf.gz,short_name=HGMD,format=vcf,type=exact,fields=CLASS%PHEN%PMID \
    --custom file=$dir_cache/inhouse.vcf.gz,short_name=inhouse,format=vcf,type=exact,fields=inhouse_AF \
    --custom file=$dir_cache/cytoBand.txt.gz,short_name=MapLoc,format=bed,type=overlap \
    --custom file=$dir_cache/FuncRegion.tsv.gz,short_name=Region,format=bed,type=overlap \
    --custom file=$dir_cache/Pfam.bed.gz,short_name=Pfam,format=bed,type=overlap \
    --custom file=$dir_cache/Repeats.bed.gz,short_name=RepeatTag,format=bed,type=overlap \
    --custom file=$dir_cache/vertebrate.bw,short_name=PhyloP_Vertebrates,format=bigwig,type=overlap \
    --custom file=$dir_cache/mammals.bw,short_name=PhyloP_Placental_Mammals,format=bigwig,type=overlap \
    --custom file=$dir_cache/GeneRegion.tsv.gz,short_name=Genes_Overlap,format=bed,type=overlap \
    --custom file=$dir_cache/PPDB.vcf.gz,short_name=PPDB,format=vcf,type=exact,fields=VARIANTID \
    --custom file=$dir_cache/IthaDb.vcf.gz,short_name=IthaDb,format=vcf,type=exact,fields=IthaID
