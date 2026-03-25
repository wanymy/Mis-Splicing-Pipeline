#在找exon文件里，找intron两端的数据，保留最短的exon
import sys
args = sys.argv
def read_file(file_path):
    dataS = {}
    dataE = {}
    with open(file_path, 'r') as exon:
        for line in exon:
            fields = line.strip().split('\t')
            key = tuple([fields[1], fields[2], fields[0]])#染色体、起始位点、基因名字 
            #key = fields[2]
            key1 = tuple([fields[1], fields[3], fields[0]])#染色体、结束位点、基因名字
            #key1 = fields[3]
            value = fields[0], fields[1], fields[2], fields[3], fields[4], fields[5], fields[6], fields[7]
            if key in dataS:
                if float(fields[5]) < float(dataS[key][5]):
                    dataS[key] = value
            else:
                dataS[key] = value
            if key1 in dataE:
                if float(fields[5]) < float(dataE[key1][5]):
                    dataE[key1] = value
            else:
                dataE[key1] = value
    return dataS,dataE

def main():

    file2_dataS,file2_dataE = read_file(args[1])
    merged_data = []
    with open(args[2], 'r') as intron:
        for line in intron:
            merged_data.append(line.strip())
            fields = line.strip().split('\t')
            key = tuple([fields[1], str(int(fields[3])+1), fields[0]]) #染色体、起始位点、基因名字
            #key = str(int(fields[3])+1)
            key1 = tuple([fields[1], str(int(fields[2])-1), fields[0]])#染色体、结束位点、基因名字
            #key1 = str(int(fields[2])-1)
            if key in file2_dataS:
                merged_data[-1] += '\t' + '\t'.join(file2_dataS[key])
            if key1 in file2_dataE:
                merged_data[-1] += '\t' + '\t'.join(file2_dataE[key1])
            info = merged_data[-1].strip().split('\t')
            if float(info[15]) + float(info[23]) + float(info[7]) == 0:
                merged_data[-1] += '\t' + '-1'
            else:
                merged_data[-1] += '\t' + str(1-float(info[7])/((float(info[15])+float(info[23]))*0.5+float(info[7])))

    with open(args[3], 'w') as f:
        for line in merged_data:
            f.write(line + '\n')

if __name__ == "__main__":
    main()
