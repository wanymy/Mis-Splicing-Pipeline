import pandas as pd
import sys

# KD1、KD2、NC1、NC2
df1 = pd.read_csv(sys.argv[1], header=None, names=["col1", "col2", "col3", "col4_1"],delim_whitespace=True)
df2 = pd.read_csv(sys.argv[2], header=None, names=["col1", "col2", "col3", "col4_2"],delim_whitespace=True)
df3 = pd.read_csv(sys.argv[3], header=None, names=["col1", "col2", "col3", "col4_3"],delim_whitespace=True)
df4 = pd.read_csv(sys.argv[4], header=None, names=["col1", "col2", "col3", "col4_4"],delim_whitespace=True)
# 将两个DataFrame按照前三列进行合并，使用outer join以包含所有行
merged_df = pd.merge(df1, df2, on=["col1", "col2", "col3"], how="outer")
merged_df = pd.merge(merged_df, df3, on=["col1", "col2", "col3"], how="outer")
merged_df = pd.merge(merged_df, df4, on=["col1", "col2", "col3"], how="outer")

# 将缺失值替换为0
merged_df = merged_df.fillna(0)

# 将合并后的第四列重命名为合并前的文件名
merged_df = merged_df.rename(columns={"col4_1": "KD1", "col4_2": "KD2", "col4_3": "NC1", "col4_4": "NC2"})

merged_df.to_csv(sys.argv[5], index=False,sep="\t",header=None)

