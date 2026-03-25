import sys
import concurrent.futures

def process_line(line, juncTable,exonTable):
    a = line.strip().split("\t")
    #注释类型
    ty = []
    #位置
    loc = []
    #距离exon的位置
    le = []
    #该位置的junction数目
    num = []
    #该exon unit的junction数目
    total_KD1 = 0
    total_KD2 = 0
    total_NC1 = 0
    total_NC2 = 0
    #总共的junction类型数目
    JCnum = 0
    # 在哈希表中查找符合条件的数据
    # 先在哈希表里查找相同的染色体，然后在这些里面循环查找里面的每一行
    if a[1] in juncTable:
        for b in juncTable[a[1]]:
            #如果在哈希表里面有在intron_exon unit之间的，在进行判断位点在exon的哪个位置
            if a[2] == b[2] and min(int(a[4]), int(a[6])) < int(b[1]) < max(int(a[4]), int(a[6])):
                if int(b[1]) == int(a[5]):
                    ty.append("exon")
                    loc.append(b[1])
                    le.append("0")
                    num.append(";".join(b[3:7]).strip("\n"))
                    total_KD1 += int(float(b[3]))
                    total_KD2 += int(float(b[4]))
                    total_NC1 += int(float(b[5]))
                    total_NC2 += int(float(b[6]))
                    JCnum += 1
                elif min(int(a[4]), int(a[5])) < int(b[1]) < max(int(a[4]), int(a[5])):
                    # 判断该点是不是exon
                    if b[1] in exonTable:
                        for c in exonTable[b[1]]:
                            if b[0] == c[1] and b[2] == c[2]:
                                ty.append("upExon")
                                loc.append(b[1])
                                le.append(str(-abs(int(b[1]) - int(a[5]))))
                                num.append(";".join(b[3:7]).strip("\n"))
                                total_KD1 += int(float(b[3]))
                                total_KD2 += int(float(b[4]))
                                total_NC1 += int(float(b[5]))
                                total_NC2 += int(float(b[6]))
                                JCnum += 1
                    else:
                        ty.append("intron")
                        loc.append(b[1])
                        le.append(str(-abs(int(b[1]) - int(a[5]))))
                        num.append(";".join(b[3:7]).strip("\n"))
                        total_KD1 += int(float(b[3]))
                        total_KD2 += int(float(b[4]))
                        total_NC1 += int(float(b[5]))
                        total_NC2 += int(float(b[6]))
                        JCnum += 1
                else:
                    # 判断该点是不是exon
                    if b[1] in exonTable:
                        for c in exonTable[b[1]]:
                            if b[0] == c[1] and b[2] == c[2]:
                                ty.append("downExon")
                                loc.append(b[1])
                                le.append(str(abs(int(b[1]) - int(a[5]))))
                                num.append(";".join(b[3:7]).strip("\n"))
                                total_KD1 += int(float(b[3]))
                                total_KD2 += int(float(b[4]))
                                total_NC1 += int(float(b[5]))
                                total_NC2 += int(float(b[6]))
                                JCnum += 1
                    else:
                        ty.append("inExon")
                        loc.append(b[1])
                        le.append(str(abs(int(b[1]) - int(a[5]))))
                        num.append(";".join(b[3:7]).strip("\n"))
                        total_KD1 += int(float(b[3]))
                        total_KD2 += int(float(b[4]))
                        total_NC1 += int(float(b[5]))
                        total_NC2 += int(float(b[6]))
                        JCnum += 1
        if JCnum == 0:
            ty.append("0")
            loc.append("0")
            le.append("0")
            num.append("0")
    tys = ",".join(ty)
    locs = ",".join(loc)
    les = ",".join(le)
    nums = ",".join(num)
    s = "\t".join([a[0], a[1], a[2], a[3], a[4], a[5], a[6], str(total_KD1),str(total_KD2),str(total_NC1),str(total_NC2), str(JCnum), tys, locs, les, nums]) + "\n"
    return s

# 读取文件1和输出文件
with open(sys.argv[1], "r") as inputFile, open(sys.argv[3], "a") as outFile:
    # 建立哈希表存储reads junction信息
    juncTable = {}
    exonTable = {}
    # 打开测序的bed文件，构建哈希表，染色体为哈希表的键，值是一个向量表，其中每一个元素是一个junction 信息
    with open(sys.argv[2], "r") as inputFile1:
        for line1 in inputFile1:
            b = line1.split("\t")
            # 将数据以b[0]为键值存入哈希表中
            if b[0] not in juncTable:
                juncTable[b[0]] = []
            juncTable[b[0]].append(b)
    #构建exon的哈希表，键是exon位点，值是chr和strand
    with open(sys.argv[1], "r") as inputFile2:
        for line2 in inputFile2:
            c = line2.split("\t")
            # 将数据以b[0]为键值存入哈希表中
            if c[5] not in exonTable:
                exonTable[c[5]] = []
            exonTable[c[5]].append(c)
    #多线程，20个核同时进行。
    with concurrent.futures.ThreadPoolExecutor(max_workers=40) as executor:
        futures = []
        for line in inputFile:
            futures.append(executor.submit(process_line, line, juncTable,exonTable))

        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            outFile.write(result)

