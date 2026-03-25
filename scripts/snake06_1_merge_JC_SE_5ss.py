import sys
args = sys.argv
# 打开JC文件和SE文件
with open(args[1], 'r') as file1, open(args[2], 'r') as file2:
    lines1 = file1.readlines()
    lines2 = file2.readlines()

# 将SE文件的数据转换为字典，以便进行比较
data2 = {}
for line in lines2:
    cols = line.strip().split("\t")  # 假设列之间使用空格分隔，根据实际情况修改分隔符
    if cols[4] == "+":
        key = tuple([cols[1],str(int(cols[3])+1),str(int(cols[2])-1),cols[4]])  # 使用SE的2、4、3、5列作为键、chr、start、end、strand
        data2[key] = cols[5:]  # 使用SE的最后4列作为值
    else:
        key = tuple([cols[1], str(int(cols[2])-1), str(int(cols[3])+1), cols[4]])  # 使用SE的2、3、4、5列作为键、chr、start、end、strand
        data2[key] = cols[5:]  # 使用SE最后四列作为值

# 打开一个新的文件来写入结果
with open(args[3], 'w') as result_file:
    for line in lines1:
        cols = line.split("\t")  # 假设列之间使用空格分隔，根据实际情况修改分隔符
        key = tuple([cols[1], cols[4], cols[5], cols[2]])  # 使用JC,2、5、6、3

        # 检查键是否存在于文件2中，如果存在，则将文件1的所有列和文件2的后4列数据合并写入结果文件
        if key in data2:
            result_line = line.strip() + '\t' + '\t'.join(data2[key]) + "\n"
            result_file.write(result_line)
        else:
            # 如果键不存在于文件2中，将文件1的所有列写入结果文件，然后将后4列填充为0
            result_line = line.strip() + "\t0\t0\t0\t0\n"
            result_file.write(result_line)

