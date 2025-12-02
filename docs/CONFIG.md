## 下载VEP cache版本相同的RefSeq annotation, 构建基因注释信息
### VEP 110
|GRCh38|GRCh37|
|----|----|
|110(GCF_000001405.40_GRCh38.p14_genomic.gff)|105.20201026(GCF_000001405.25_GRCh37.p13_genomic.gff)|
### 网址
https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/annotation_releases/
### 下载
wget -c https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.gff.gz

wget -c https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/annotation_releases/110/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz
### 排序
zgrep -v ^# GCF_000001405.25_GRCh37.p13_genomic.gff.gz | sort -k 1,1 -k 4,4n -k 5,5n -t$'\t' | bgzip -f > GCF_000001405.25_GRCh37.p13_genomic.gff.sort.gz

tabix -f -p gff GCF_000001405.25_GRCh37.p13_genomic.gff.sort.gz

zgrep -v ^# GCF_000001405.40_GRCh38.p14_genomic.gff.gz | sort -k 1,1 -k 4,4n -k 5,5n -t$'\t' | bgzip -f > GCF_000001405.40_GRCh38.p14_genomic.gff.sort.gz

tabix -f -p gff GCF_000001405.40_GRCh38.p14_genomic.gff.sort.gz
### 提取gff信息, 1 base
python3 process_gff.py GCF_000001405.25_GRCh37.p13_genomic.gff.sort.gz GCF_000001405.25_GRCh37.p13_genomic.gff.tsv

python3 process_gff.py GCF_000001405.40_GRCh38.p14_genomic.gff.sort.gz GCF_000001405.40_GRCh38.p14_genomic.gff.tsv
### 补充特征信息, 1 base
python3 add_intron.py GCF_000001405.25_GRCh37.p13_genomic.gff.tsv GCF_000001405.25_GRCh37.p13_genomic.gff.add_intron.tsv

python3 add_intron.py GCF_000001405.40_GRCh38.p14_genomic.gff.tsv GCF_000001405.40_GRCh38.p14_genomic.gff.add_intron.tsv
### 转录本列表
grep -v chromosome GCF_000001405.25_GRCh37.p13_genomic.gff.tsv | cut -f1,4 | sort -k 1,1V | uniq > GCF_000001405.25_GRCh37.p13_genomic.gff.trans.list

grep -v chromosome GCF_000001405.40_GRCh38.p14_genomic.gff.tsv | cut -f1,4 | sort -k 1,1V | uniq > GCF_000001405.40_GRCh38.p14_genomic.gff.trans.list
### 构造FuncRegion, 0 base
python3 make_funcregion.py -exon_cds GCF_000001405.25_GRCh37.p13_genomic.gff.tsv -tran GCF_000001405.25_GRCh37.p13_genomic.gff.trans.list -out GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.tsv

python3 make_funcregion.py -exon_cds GCF_000001405.40_GRCh38.p14_genomic.gff.tsv -tran GCF_000001405.40_GRCh38.p14_genomic.gff.trans.list -out GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.tsv
### 排序,压缩,建索引
grep -v chromosome GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.tsv | awk '{print $1"\t"$2"\t"$3"\t"$7"|"$11"|"$8"|"$9"|"$10"|"$4"|"$5"|"$6}' | sort -k 1,1V -k 2,2n -k 3,3n > GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.sort.tsv

bgzip -f GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.sort.tsv

tabix -p bed GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.sort.tsv.gz

grep -v chromosome GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.tsv | awk '{print $1"\t"$2"\t"$3"\t"$7"|"$11"|"$8"|"$9"|"$10"|"$4"|"$5"|"$6}' | sort -k 1,1V -k 2,2n -k 3,3n > GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.sort.tsv

bgzip -f GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.sort.tsv

tabix -p bed GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.sort.tsv.gz
### 重命名
cp GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.sort.tsv.gz FuncRegion_GRCh37.tsv.gz

cp GCF_000001405.25_GRCh37.p13_genomic.gff.funcregion.sort.tsv.gz.tbi FuncRegion_GRCh37.tsv.gz.tbi

cp GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.sort.tsv.gz FuncRegion_GRCh38.tsv.gz

cp GCF_000001405.40_GRCh38.p14_genomic.gff.funcregion.sort.tsv.gz.tbi FuncRegion_GRCh38.tsv.gz.tbi

## build VPP config
### exon num
python3 exon_count.py GCF_000001405.25_GRCh37.p13_genomic.gff.tsv exon_num_GRCh37.txt

python3 exon_count.py GCF_000001405.40_GRCh38.p14_genomic.gff.tsv exon_num_GRCh38.txt
### id symbol
grep -v chromosome GCF_000001405.25_GRCh37.p13_genomic.gff.tsv | awk '{print $6"\t"$5}' | sort | uniq > id_symbol_GRCh37.txt

grep -v chromosome GCF_000001405.40_GRCh38.p14_genomic.gff.tsv | awk '{print $6"\t"$5}' | sort | uniq > id_symbol_GRCh38.txt
### 合并refseq注释中基因名称
python3 merge_id_symbol.py
### HGNC 20241029
wget https://ftp-trace.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz
### 基因名称检查和矫正为HGNC
python3 symbol_check_and_fix.py id_symbol.txt Homo_sapiens.gene_info.gz id_symbol_fix.txt

cp id_symbol_fix.txt id_symbol_GRCh37.txt

cp id_symbol_fix.txt id_symbol_GRCh38.txt
### MANE https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/
wget https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.3/MANE.GRCh38.v1.3.summary.txt.gz
### transcript info
python3 get_transcript_info.py MANE.GRCh38.v1.3.summary.txt.gz FuncRegion_GRCh37.tsv.gz trans_info_GRCh37.txt

python3 get_transcript_info.py MANE.GRCh38.v1.3.summary.txt.gz FuncRegion_GRCh38.tsv.gz trans_info_GRCh38.txt
### 转录本选择, MANE > RefSeq Select > Max Length
python3 transcript_select.py GCF_000001405.25_GRCh37.p13_genomic.gff.add_intron.tsv trans_info_GRCh37.txt id_symbol_GRCh37.txt transcript_select_GRCh37.txt

python3 transcript_select.py GCF_000001405.40_GRCh38.p14_genomic.gff.add_intron.tsv trans_info_GRCh38.txt id_symbol_GRCh38.txt transcript_select_GRCh38.txt
