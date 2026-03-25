import sys
import pandas as pd
from scipy.stats import fisher_exact
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

# 读取数据文件
df = pd.read_csv(sys.argv[1], sep='\t',header=None)

# 添加表头
header = ['col_{}'.format(i) for i in range(df.shape[1])]
df.columns = header

# 计算每个基因的P值
#p_values = []
#for i in range(df.shape[0]):
#    exp_data = [int(float(df.iloc[i, 12]))+int(float(df.iloc[i,17])),
#    (int(float(df.iloc[i, 11]))+int(float(df.iloc[i,16])))-(int(float(df.iloc[i, 12]))+int(float(df.iloc[i,17])))]
#    ctrl_data = [int(float(df.iloc[i, 22]))+int(float(df.iloc[i,27])),
#    (int(float(df.iloc[i, 21]))+int(float(df.iloc[i,26])))-(int(float(df.iloc[i, 22]))+int(float(df.iloc[i,27])))]
#    t, p = fisher_exact([exp_data, ctrl_data])
#    p_values.append(p)

p_values = df.iloc[:, -1]

# 对P值进行多重比较校正
p_adjusted = multipletests(p_values, method='fdr_bh')[1]

# 将P值和多重比较校正后的P值添加到数据框中
df['p_adjusted'] = p_adjusted
# 指定列名
header = ["Gene","chr","strand","exon_number","Unit_start","exon_start","exon_end",
"site_number","site_type","site_loaction","distance",
"Unit_JC_KD1","Site_JC_KD1","Ratio_KD1","exon_JC_KD1","SFI_KD1",
"Unit_JC_KD2","Site_JC_KD2","Ratio_KD2","exon_JC_KD2","SFI_KD2",
"Unit_JC_NC1","Site_JC_NC1","Ratio_NC1","exon_JC_NC1","SFI_NC1",
"Unit_JC_NC2","Site_JC_NC2","Ratio_NC2","exon_JC_NC2","SFI_NC2","p_value","p_adjusted"]
df.columns = header
# 将处理后的数据写入新文件
df.to_csv(sys.argv[2], sep='\t', index=False)

