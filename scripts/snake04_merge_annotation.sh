#合并3‘ss和5‘ss的junction信息
#只用输入一个文件，即可输出结果，首先要拆名字。输入一个文件的完整路径，如KD1
#提取文件路径
dir0=`dirname $1`
#提取文件上一层路径
dir=`dirname $dir0`
#提取文件名字
line=`basename $1`
#拆分文件名字
array=(${line//-/ })
mkdir -p $dir/${array[0]}-merge
#合并3‘ss 
python scripts/snake04_3_merge_3ss_juntion.py $dir/${array[0]}-1/${array[0]}-1_3ss.txt \
$dir/${array[0]}-2/${array[0]}-2_3ss.txt \
$dir/NC1/NC1_3ss.txt \
$dir/NC2/NC2_3ss.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-merge_3ss.txt
#合并5’ss
python scripts/snake04_3_merge_3ss_juntion.py $dir/${array[0]}-1/${array[0]}-1_5ss.txt \
$dir/${array[0]}-2/${array[0]}-2_5ss.txt \
$dir/NC1/NC1_5ss.txt \
$dir/NC2/NC2_5ss.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-merge_5ss.txt
#找每一个JC与unit的结合信息
python scripts/snake04_4_select_junction.py database/Unit_3ss_uniq_chrXX_nonoverlap.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-merge_3ss.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-junction_3ss.txt 

python scripts/snake04_4_select_junction.py database/Unit_5ss_uniq_chrXX_nonoverlap.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-merge_5ss.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-junction_5ss.txt

#拆分每个事件
python scripts/snake04_1_split_site.py $dir/${array[0]}-merge/Temp_${array[0]}-junction_3ss.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-3ss_split.txt

python scripts/snake04_1_split_site.py $dir/${array[0]}-merge/Temp_${array[0]}-junction_5ss.txt \
$dir/${array[0]}-merge/Temp_${array[0]}-5ss_split.txt
#计算pvalue
awk 'BEGIN {OFS="|"; print "ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncFormLen\tSkipFormLen"} {for (i=1; i<=NF; i++) {printf "%s", $i; if (i < NF) printf OFS} print "\t"$13","$18"\t"$12-$13","$17-$18"\t"$23","$28"\t"$22-$23","$27-$28"\t1\t1"}' $dir/${array[0]}-merge/Temp_${array[0]}-3ss_split.txt > \
$dir/${array[0]}-merge/Temp_${array[0]}-3ss_split_rmatsP.txt
rmats_path=$(grep "rmats:" config.yaml | awk '{print $2}' | tr -d '"')
$rmats_path \
-i $dir/${array[0]}-merge/Temp_${array[0]}-3ss_split_rmatsP.txt \
-t 50 -o $dir/${array[0]}-merge/Temp_${array[0]}-3ss_split_P.txt -c 0.001
awk 'NR > 1{print $1"\t"$8}' $dir/${array[0]}-merge/Temp_${array[0]}-3ss_split_P.txt | \
sed 's/|/\t/g' > $dir/${array[0]}-merge/Temp_${array[0]}-3ss_split_pvalue.txt

awk 'BEGIN {OFS="|"; print "ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncFormLen\tSkipFormLen"} {for (i=1; i<=NF; i++) {printf "%s", $i; if (i < NF) printf OFS} print "\t"$13","$18"\t"$12-$13","$17-$18"\t"$23","$28"\t"$22-$23","$27-$28"\t1\t1"}' $dir/${array[0]}-merge/Temp_${array[0]}-5ss_split.txt > \
$dir/${array[0]}-merge/Temp_${array[0]}-5ss_split_rmatsP.txt
$rmats_path \
-i $dir/${array[0]}-merge/Temp_${array[0]}-5ss_split_rmatsP.txt \
-t 50 -o $dir/${array[0]}-merge/Temp_${array[0]}-5ss_split_P.txt -c 0.001
awk 'NR > 1{print $1"\t"$8}' $dir/${array[0]}-merge/Temp_${array[0]}-5ss_split_P.txt |\
sed 's/|/\t/g' > $dir/${array[0]}-merge/Temp_${array[0]}-5ss_split_pvalue.txt

#计算padj加tittle
python scripts/snake04_2_pvalue.py $dir/${array[0]}-merge/Temp_${array[0]}-3ss_split_pvalue.txt \
$dir/${array[0]}-merge/${array[0]}-3ss_split_padj.txt

python scripts/snake04_2_pvalue.py $dir/${array[0]}-merge/Temp_${array[0]}-5ss_split_pvalue.txt \
$dir/${array[0]}-merge/${array[0]}-5ss_split_padj.txt

#del process file
rm $dir/${array[0]}-merge/Temp*
