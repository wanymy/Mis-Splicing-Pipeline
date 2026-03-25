#rm(list = ls())
library(ggplot2)
#library(R.utils)
library(clusterProfiler)
#R.utils::setOption("clusterProfiler.download.method",'auto')
#options(clusterProfiler.download.method = "wget")
options(stringsAsFactors = FALSE)
control1<-read.table(file = snakemake@input[["NC1"]],sep = "\t",header = T)[,c(1,7)]
colnames(control1) <- c("gene_id","control1")
control2<-read.table(file = snakemake@input[["NC2"]],sep = "\t",header = T)[,c(1,7)]
colnames(control2) <- c("gene_id","control2")
treat1<-read.table(file = snakemake@input[["KD1"]],sep = "\t",header = T)[,c(1,7)]
colnames(treat1) <- c("gene_id","treat1")
treat2<-read.table(file = snakemake@input[["KD2"]],sep = "\t",header = T)[,c(1,7)]
colnames(treat2) <- c("gene_id","treat2")
raw_count <- merge(merge(control1, control2, by="gene_id"), merge(treat1, treat2, by="gene_id"))
row.names(raw_count) <- raw_count[,1]
raw_count_filt <- raw_count[,-1]
library(tidyverse)
library(DESeq2)
condition <- factor(c(rep("control",2),rep("treat",2)), levels = c("control","treat"))
colData <- data.frame(row.names=colnames(raw_count_filt), condition)
dds <- DESeqDataSetFromMatrix(raw_count_filt, colData, design= ~ condition)
dds <- DESeq(dds)
res= results(dds)
res = res[order(res$padj),]
if(!dir.exists(snakemake@params[["TableDir"]])){
    dir.create(snakemake@params[["TableDir"]],recursive = T)
}
write.csv(res,file=snakemake@output[[1]])

diff_gene_deseq2 <-subset(res, padj < 0.05 & abs(log2FoldChange) > 1)
write.csv(diff_gene_deseq2,file=snakemake@params[["DEG"]])

#GO分析
library(AnnotationHub)  #library导入需要使用的数据包
library(org.Hs.eg.db)   #人类注释数据库
library(clusterProfiler)
#library(KEGG.db)
diff_gene_up <- subset(diff_gene_deseq2,log2FoldChange > 1)
gene <- unique(rownames(diff_gene_up))

gene.GO <- enrichGO(gene = gene,
                    OrgDb = org.Hs.eg.db,
                    keyType = "SYMBOL",
                    ont = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.005,
                    readable = T)
if(!is.null(gene.GO)){
write.table(gene.GO,file = snakemake@params[["GOuptxt"]],sep = "\t")
dat = read.table(snakemake@params[["GOuptxt"]],header = T,sep = "\t")
}
geneID <- bitr(gene, fromType = "SYMBOL",
               toType = c("ENTREZID"),
               OrgDb = org.Hs.eg.db)
gene.KEGG <- enrichKEGG(gene = geneID$ENTREZID,
                        organism = "hsa",
                        keyType = "kegg",
                        pvalueCutoff = 0.05,
                        pAdjustMethod = "BH",
                        minGSSize = 10,
                        maxGSSize = 500,
                        qvalueCutoff = 0.05,
                        use_internal_data = F)
if(!is.null(gene.KEGG)){
    gene.KEGG <- setReadable(gene.KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    write.table(gene.KEGG,file = snakemake@params[["KEGGuptxt"]],sep = "\t")
}
diff_gene_down <- subset(diff_gene_deseq2,log2FoldChange < -1)
gene <- unique(rownames(diff_gene_down))
gene.GO <- enrichGO(gene = gene,
                    OrgDb = org.Hs.eg.db,
                    keyType = "SYMBOL",
                    ont = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.005,
                    readable = T)
if(!is.null(gene.GO)){
write.table(gene.GO,file = snakemake@params[["GOdowntxt"]],sep = "\t")
dat = read.table(snakemake@params[["GOdowntxt"]],header = T,sep = "\t")
}
geneID <- bitr(gene, fromType = "SYMBOL",
               toType = c("ENTREZID"),
               OrgDb = org.Hs.eg.db)
gene.KEGG <- enrichKEGG(gene = geneID$ENTREZID,
                        organism = "hsa",
                        keyType = "kegg",
                        pvalueCutoff = 0.05,
                        pAdjustMethod = "BH",
                        minGSSize = 10,
                        maxGSSize = 500,
                        qvalueCutoff = 0.05,
                        use_internal_data = F)
if(!is.null(gene.KEGG)){
    gene.KEGG <- setReadable(gene.KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    write.table(gene.KEGG,file = snakemake@params[["KEGGdowntxt"]],sep = "\t")
}
rm(list = ls())
