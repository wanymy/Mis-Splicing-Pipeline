#输入bed文件，输出3ss和5ss
import sys
with open(sys.argv[1],"r") as inputFile, open(sys.argv[2],"a") as outFile3, open(sys.argv[3],"a") as outFile5:
    for line in inputFile:
        a=line.split("\t")
        n=int(a[9])
        l=a[10].split(",")
        s=a[11].split(",")
        for i in range(1,n):
            if a[5] == "+":
                s3 = "\t".join([a[0],str(int(a[1])+int(s[i])+1),a[3],a[5]])+"\n"
                s5 = "\t".join([a[0],str(int(a[1])+int(l[i-1])+int(s[i-1])),a[3],a[5]])+"\n"
            else:
                s3 = "\t".join([a[0],str(int(a[1])+int(l[i-1])+int(s[i-1])),a[3],a[5]])+"\n"
                s5 = "\t".join([a[0],str(int(a[1])+int(s[i])+1),a[3],a[5]])+"\n"
            outFile3.write(s3)
            outFile5.write(s5)
