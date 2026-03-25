#输入bed文件，输出3ss和5ss
#name chr strand exon_number start exon_start exon_end site_number site_type site_loaction distance 
#KD1{junction_number;JC;ratio(JC/(unit_JC));exon_JC;SFI} 
#KD2{junction_number;JC;ratio;exon_JC;SFI} 
#NC1{junction_number;JC;ratio;exon_JC;SFI} 
#NC2{junction_number;JC;ratio;exon_JC;SFI} 
import sys
with open(sys.argv[1],"r") as inputFile, open(sys.argv[2],"a") as outFile:
    for line in inputFile:
        a=line.strip().split("\t")
        n=int(a[11])
        s="\t".join(a[0:7])
        ty=a[12].split(",")
        site=a[13].split(",")
        dis=a[14].split(",")
        val=a[15].split(",")
        #先确定exon位置，如果没有输出$5,SFI为0
        for i in range(0,n):
            if "exon" in ty:
                exonIndex=ty.index("exon")
# KD1
                if int(a[7]) == 0 or int(float(val[i].split(";")[0]))+int(float(val[exonIndex].split(";")[0])) == 0:
                    KD1 = "\t".join([a[7],"0","0","0","0"])
                else:
                    KD1 = "\t".join([a[7],val[i].split(";")[0],str(int(float(val[i].split(";")[0]))/int(a[7])),val[exonIndex].split(";")[0],str(int(float(val[exonIndex].split(";")[0]))/int(a[7]))])
# KD2
                if int(a[8]) == 0 or int(float(val[i].split(";")[1]))+int(float(val[exonIndex].split(";")[1])) == 0:
                    KD2 = "\t".join([a[8],"0","0","0","0"])
                else: 
                    KD2 = "\t".join([a[8],val[i].split(";")[1],str(int(float(val[i].split(";")[1]))/int(a[8])),val[exonIndex].split(";")[1],str(int(float(val[exonIndex].split(";")[1]))/int(a[8]))])
# NC1
                if int(a[9]) == 0 or int(float(val[i].split(";")[2]))+int(float(val[exonIndex].split(";")[2])) == 0:
                    NC1 = "\t".join([a[9],"0","0","0","0"])
                else: 
                    NC1 = "\t".join([a[9],val[i].split(";")[2],str(int(float(val[i].split(";")[2]))/int(a[9])),val[exonIndex].split(";")[2],str(int(float(val[exonIndex].split(";")[2]))/int(a[9]))])
# NC2
                if int(a[10]) == 0 or int(float(val[i].split(";")[3]))+int(float(val[exonIndex].split(";")[3])) == 0:
                    NC2 = "\t".join([a[10],"0","0","0","0"])
                else: 
                    NC2 = "\t".join([a[10],val[i].split(";")[3],str(int(float(val[i].split(";")[3]))/int(a[10])),val[exonIndex].split(";")[3],str(int(float(val[exonIndex].split(";")[3]))/int(a[10]))])
                s3 = "\t".join([s,a[11],ty[i],site[i],dis[i],KD1,KD2,NC1,NC2])+"\n"
                outFile.write(s3)
            else:
                if int(a[7]) == 0:
                    KD1 = "\t".join(["0","0","0","0","0"])
                else: 
                    KD1 = "\t".join([a[7],val[i].split(";")[0],"1","0","0"])
                if int(a[8]) == 0:
                    KD2 = "\t".join(["0","0","0","0","0"])
                else: 
                    KD2 = "\t".join([a[8],val[i].split(";")[1],"1","0","0"])
                if int(a[9]) == 0:
                    NC1 = "\t".join(["0","0","0","0","0"])
                else: 
                    NC1 = "\t".join([a[9],val[i].split(";")[2],"1","0","0"])
                if int(a[10]) == 0:
                    NC2 = "\t".join(["0","0","0","0","0"])
                else: 
                    NC2 = "\t".join([a[10],val[i].split(";")[3],"1","0","0"])  
                s3 = "\t".join([s,a[11],ty[i],site[i],dis[i],KD1,KD2,NC1,NC2])+"\n"
                outFile.write(s3) 
            
          
