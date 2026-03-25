# $1是bed文件，$2输出路径，$3文件名字前缀
#!/bin/bash
mkdir -p $2
rm $2/*
#先把reads的R1和R2的方向变一变，reads 2 特异性
awk '$4~/[1]$/ {{print $0}}' $1|sed 's/\t+\t/\tminus\t/g'|sed 's/\t-\t/\tplus\t/g'|sed 's/\tplus\t/\t+\t/g'|sed 's/\tminus\t/\t-\t/g' > $2/Temp_$3_1.bed
awk '$4~/[2]$/ {{print $0}}' $1 > $2/Temp_$3_2.bed
cat $2/Temp_$3_1.bed $2/Temp_$3_2.bed > $2/Temp_$3_3.bed

#只选择junction分为两段和多段的reads,从其中提取出3ss和5ss,四列染色体，位置，名字，链
python scripts/from_bed12_to_3ss.5ss.py $2/Temp_$3_3.bed $2/Temp_$3_3ss.txt $2/Temp_$3_5ss.txt
#统计每一个位置的数量
awk '{print $1"\t"$2"\t"$4}' $2/Temp_$3_3ss.txt|sort|uniq -c|awk '{print $2"\t"$3"\t"$4"\t"$1}' > $2/$3_3ss.txt
awk '{print $1"\t"$2"\t"$4}' $2/Temp_$3_5ss.txt|sort|uniq -c|awk '{print $2"\t"$3"\t"$4"\t"$1}'> $2/$3_5ss.txt
#判断每一个unit中有几个junction，各有多少数目。第一个是exon上的reads。
#python select_junction_in_unit_multi.py /nfs-data1/wangmy/Project/exon_unit/Unit_3ss_uniq.txt $2/$3_3ss.txt $2/$3_unit_junction_3ss.txt &
#python select_junction_in_unit_multi.py /nfs-data1/wangmy/Project/exon_unit/Unit_5ss_uniq.txt $2/$3_5ss.txt $2/$3_unit_junction_5ss.txt
rm $2/Temp*
