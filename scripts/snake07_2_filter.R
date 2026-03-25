library(ggplot2)
library(dplyr)
#3ss and 5ss 信息
ss3 <- read.table(file = snakemake@input[["ss3"]],header =  T)
ss3_2 <- ss3 %>%
  group_by(site_loaction) %>%
  slice(which.max((SFI_NC1+SFI_NC2)/2))
ss3_2$SFIchange <- ((ss3_2$SFI_KD1 + ss3_2$SFI_KD2) - (ss3_2$SFI_NC1 + ss3_2$SFI_NC2))/2
ss3_2$SEchange <- ((ss3_2$SE_KD1 + ss3_2$SE_KD2) - (ss3_2$SE_NC1 + ss3_2$SE_NC2))/2
ss3_2$SFIFC <- ifelse(ss3_2$SFI_NC1 + ss3_2$SFI_NC2 == 0 & ss3_2$SFI_KD1 + ss3_2$SFI_KD2 == 0,1,
                      ifelse(ss3_2$SFI_NC1 + ss3_2$SFI_NC2 == 0,(ss3_2$SFI_KD1 + ss3_2$SFI_KD2)/0.000001,
                            ifelse(ss3_2$SFI_KD1 + ss3_2$SFI_KD2 == 0,0.000001/(ss3_2$SFI_NC1 + ss3_2$SFI_NC2),
                                  (ss3_2$SFI_KD1 + ss3_2$SFI_KD2)/(ss3_2$SFI_NC1 + ss3_2$SFI_NC2))))
##exon的剪切情况
exon <- ss3_2[ss3_2$site_type == "exon",]
#NC中正常剪切要有一定比例，至少有一半以上是正常剪切
exon <- subset(exon, SFI_NC1 > 0.5 & SFI_NC2 > 0.5 )
#exonunit 不管是KD还是NC都小于20，说明这个exonunit并不表达或者说没有测到
exon <- subset(exon, (Unit_JC_KD1 > 19 | Unit_JC_KD2 > 19) &
                    (Unit_JC_NC1 > 19 | Unit_JC_NC2 > 19))
exon$padj <- ifelse(exon$p_adjusted < 0.05,"padj < 0.05","padj >= 0.05")
exon$treat <- snakemake@params[["RBP"]]
exon$end <- "3ss"
#保存文件
write.table(exon,file = snakemake@output[["ss3"]],sep = "\t",col.names = TRUE)
## mis-splicing
#去除exon
nonexon <- ss3_2[ss3_2$site_type != "exon",]
nonexon$change <- ((nonexon$Ratio_KD1 + nonexon$Ratio_KD2) - (nonexon$Ratio_NC1 + nonexon$Ratio_NC2))/2
nonexon <- nonexon[nonexon$p_adjusted < 0.05,]
#如果在KD和NC中，exon都不表达，说明这个exonunit应该是不表达的0.1
nonexon <- subset(nonexon, SFI_NC1 > 0.5 & SFI_NC2 > 0.5 )
#exonunit 不管是KD还是NC都小于10，说明这个exonunit并不表达
nonexon <- subset(nonexon, (Unit_JC_KD1 > 19 | Unit_JC_KD2 > 19) &
                 (Unit_JC_NC1 > 19 | Unit_JC_NC2 > 19))
#change >= 0.01
MSintron3 <- nonexon[nonexon$site_type == "intron" & nonexon$change >= 0.01 &
                    nonexon$Ratio_KD1 >= 0.01 & nonexon$Ratio_KD2 >= 0.01,]
MSall3 <- nonexon[abs(nonexon$change) >= 0.01,]
MSall3$Type <- "AQR_3ss"
MSintron3$Type <- "AQR_3ss"
write.table(MSintron3,file = snakemake@params[["ss3"]],sep = "\t",col.names = TRUE)
write.table(MSall3,file = snakemake@params[["ss3_1"]],sep = "\t",col.names = TRUE)
##################################################################################
ss5 <- read.table(file = snakemake@input[["ss5"]],header =  T)
ss5_2 <- ss5 %>%
  group_by(site_loaction) %>%
  slice(which.max((SFI_NC1+SFI_NC2)/2))
ss5_2$SFIchange <- ((ss5_2$SFI_KD1 + ss5_2$SFI_KD2) - (ss5_2$SFI_NC1 + ss5_2$SFI_NC2))/2
ss5_2$SEchange <- ((ss5_2$SE_KD1 + ss5_2$SE_KD2) - (ss5_2$SE_NC1 + ss5_2$SE_NC2))/2
ss5_2$SFIFC <- ifelse(ss5_2$SFI_NC1 + ss5_2$SFI_NC2 == 0 & ss5_2$SFI_KD1 + ss5_2$SFI_KD2 == 0,1,
                      ifelse(ss5_2$SFI_NC1 + ss5_2$SFI_NC2 == 0,(ss5_2$SFI_KD1 + ss5_2$SFI_KD2)/0.000001,
                            ifelse(ss5_2$SFI_KD1 + ss5_2$SFI_KD2 == 0,0.000001/(ss5_2$SFI_NC1 + ss5_2$SFI_NC2),
                                  (ss5_2$SFI_KD1 + ss5_2$SFI_KD2)/(ss5_2$SFI_NC1 + ss5_2$SFI_NC2))))
##exon的剪切情况
exon <- ss5_2[ss5_2$site_type == "exon",]
#NC中正常剪切要有一定比例，至少有一半以上是正常剪切
exon <- subset(exon, SFI_NC1 > 0.5 & SFI_NC2 > 0.5 )
#exonunit 不管是KD还是NC都小于20，说明这个exonunit并不表达或者说没有测到
exon <- subset(exon, (Unit_JC_KD1 > 19 | Unit_JC_KD2 > 19) &
                    (Unit_JC_NC1 > 19 | Unit_JC_NC2 > 19))
exon$padj <- ifelse(exon$p_adjusted < 0.05,"padj < 0.05","padj >= 0.05")
exon$treat <- snakemake@params[["RBP"]]
exon$end <- "5ss"
#保存文件
write.table(exon,file = snakemake@output[["ss5"]],sep = "\t",col.names = TRUE)
## mis-splicing
#去除exon
nonexon <- ss5_2[ss5_2$site_type != "exon",]
nonexon$change <- ((nonexon$Ratio_KD1 + nonexon$Ratio_KD2) - (nonexon$Ratio_NC1 + nonexon$Ratio_NC2))/2
nonexon <- nonexon[nonexon$p_adjusted < 0.05,]
#如果在KD和NC中，exon都不表达，说明这个exonunit应该是不表达的0.1
nonexon <- subset(nonexon, SFI_NC1 > 0.5 & SFI_NC2 > 0.5 )
#exonunit 不管是KD还是NC都小于10，说明这个exonunit并不表达
nonexon <- subset(nonexon, (Unit_JC_KD1 > 19 | Unit_JC_KD2 > 19) &
                 (Unit_JC_NC1 > 19 | Unit_JC_NC2 > 19))
#change >= 0.01
MSintron5 <- nonexon[nonexon$site_type == "intron" & nonexon$change >= 0.01 &
                    nonexon$Ratio_KD1 >= 0.01 & nonexon$Ratio_KD2 >= 0.01,]
MSall5 <- nonexon[abs(nonexon$change) >= 0.01,]
MSall5$Type <- "AQR_5ss"
MSintron5$Type <- "AQR_5ss"
write.table(MSintron5,file = snakemake@params[["ss5"]],sep = "\t",col.names = TRUE)
write.table(MSall5,file = snakemake@params[["ss5_1"]],sep = "\t",col.names = TRUE)
