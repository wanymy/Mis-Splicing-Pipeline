configfile: "config.yaml"

samples = config["samples"]
rawdata = config["rawdata"]
rawdata1 = config["rawdata1"]

rule all:
    input:
        # 01_build_index
        expand(rawdata+"/FASTQC/{sample}/{sample}_R1_fastqc.html", sample=samples),
        expand(rawdata+"/FASTQC/{sample}_cutadapt/{sample}_R1_1_fastqc.html", sample=samples),
        expand(rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam", sample=samples),
        expand(rawdata+"/BigBed/{sample}/{sample}.bed", sample=samples),
        expand(rawdata+"/BigWig_nor/{sample}.Forward.bw", sample=samples),
        expand(rawdata+"/htseq_count/{sample}/{sample}_count.txt", sample=samples),
        
        # 02_track
        expand(rawdata+"/BigWig/{sample}/{sample}_plus.bw", sample=samples),
        expand(rawdata+"/BigWig/{sample}/{sample}_Junction_plus.bw", sample=samples),
        
        # 03_Find_Junc
        expand(rawdata1+"/{sample}/{sample}_final.txt", sample=samples),
        
        # 05_SE
        expand(rawdata+"/featurecount/{sample}/{sample}_exon_count.txt", sample=samples),
        expand(rawdata+"/featurecount/{sample}/{sample}_intron_RPKM.txt", sample=samples),
        expand(rawdata+"/SE/{sample}/{sample}_SE.txt", sample=samples),
        
        # 06_merge_JC_SE
        expand(rawdata+"/SE/{sample}-merge/{sample}_SE.txt", sample=samples),
        expand(rawdata+"/JC/{sample}-merge/{sample}-3ss_SE.txt", sample=samples),
        
        # 07_DEG_filter
        expand(rawdata+"/Table/{sample}/{sample}_all.csv", sample=samples)

include: "rules/01_build_index.smk"
include: "rules/02_track.smk"
include: "rules/03_Find_Junc.smk"
include: "rules/04_merge_annotation.smk"
include: "rules/05_SE.smk"
include: "rules/06_merge_JC_SE.smk"
include: "rules/07_DEG_filter.smk"
