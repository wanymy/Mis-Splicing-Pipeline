rule fastqc:
    input:
        R1 = rawdata1+"/Rawdata/{sample}_R1.fq.gz",
        R2 = rawdata1+"/Rawdata/{sample}_R2.fq.gz"
    log:
        R1 = rawdata+"/FASTQC/{sample}/{sample}_R1.log",
        R2 = rawdata+"/FASTQC/{sample}/{sample}_R2.log",
    output:
        rawdata + "/FASTQC/{sample}/{sample}_R1_fastqc.html"
    params:
        rawdata+"/FASTQC/{sample}"
    threads: 60
    shell:
        """
        fastqc {input.R1} -o {params} -t {threads} > {log.R1} 2>&1
        fastqc {input.R2} -o {params} -t {threads} > {log.R2} 2>&1 
        """

rule Cutadapt:
    input:
        rawdata1 + "/Rawdata/{sample}_R1.fq.gz",
        rawdata1 + "/Rawdata/{sample}_R2.fq.gz"
    output:
        O= temp(rawdata+"/CUTADAPT/{sample}/{sample}_R1_1.fq"),
        P= temp(rawdata+"/CUTADAPT/{sample}/{sample}_R2_2.fq")
    threads: 50
    shell:
        """
        cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC -A AGATCGGAAGAGCGTCGT -o {output.O} -p {output.P} {input} -m 18 --cores {threads}
        """

rule fastqc1:
    input:
        R1 = rawdata+"/CUTADAPT/{sample}/{sample}_R1_1.fq",
        R2 = rawdata+"/CUTADAPT/{sample}/{sample}_R2_2.fq"
    log:
        R1 = rawdata+"/FASTQC/{sample}_cutadapt/{sample}_R1_1.log",
        R2 = rawdata+"/FASTQC/{sample}_cutadapt/{sample}_R2_2.log",
    output:
        rawdata+"/FASTQC/{sample}_cutadapt/{sample}_R1_1_fastqc.html"
    params:
        rawdata+"/FASTQC/{sample}_cutadapt"
    threads: 50
    shell:
        """
        fastqc {input.R1} -o {params} -t {threads} > {log.R1} 2>&1
        fastqc {input.R2} -o {params} -t {threads} > {log.R2} 2>&1
        """

rule Remove_rRNA_Bowtie2:
    input:
        r1 = rawdata+"/CUTADAPT/{sample}/{sample}_R1_1.fq",
        r2 = rawdata+"/CUTADAPT/{sample}/{sample}_R2_2.fq"
    output:
        sam = temp(rawdata + "/Mapping/Remove_rRNA/{sample}/{sample}.sam"),
        O = temp(rawdata + "/Mapping/Remove_rRNA/{sample}/un-conc-mate.1"),
        P = temp(rawdata + "/Mapping/Remove_rRNA/{sample}/un-conc-mate.2")
    params:
        idx = config["database"]["rRNA_index"],
        fqPath = rawdata+"/Mapping/Remove_rRNA/{sample}",
    log:
        rawdata+"/Mapping/Remove_rRNA/{sample}/{sample}.log"
    threads: 50
    shell:
        """
        bowtie2 -x {params.idx} -1 {input.r1} -2 {input.r2} -p {threads} -S {output.sam} --un-conc {params.fqPath} 1>{log} 2>&1
        """

rule mapping:
    input:
        R1=rawdata+"/Mapping/Remove_rRNA/{sample}/un-conc-mate.1",
        R2=rawdata+"/Mapping/Remove_rRNA/{sample}/un-conc-mate.2"
    output:
        rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam"
    params:
        Index=config["database"]["STAR_index"],
        Map=rawdata+"/Mapping/{sample}/{sample}_",
        Gtf=config["database"]["GTF"]
    threads: 60
    shell:
        """
        STAR --runMode alignReads --runThreadN {threads}  \
        --genomeDir {params.Index} --sjdbGTFfile {params.Gtf} \
        --genomeLoad NoSharedMemory --sjdbOverhang 100 \
        --readFilesIn {input.R1} {input.R2} \
        --outSAMunmapped None --outFilterMultimapNmax 1\
        --outSAMmultNmax 1 \
        --outFilterMatchNminOverLread 0.66 --outFilterScoreMin 0 --outFilterScoreMinOverLread 0.66 \
        --outFileNamePrefix {params.Map} \
        --outSAMtype BAM Unsorted --outFilterMismatchNmax 5 --outFilterType BySJout --outSAMattributes All  \
        --outReadsUnmapped Fastx --alignEndsType Local
        """

rule Index:
    input:
        rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam"
    output:
        rmdup = temp(rawdata+"/Mapping/{sample}/{sample}_removeDUP.bam"),
        index = rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam.bai",
        Bed = rawdata+"/BigBed/{sample}/{sample}.bed"
    threads: 60
    shell:
        """
        samtools sort {input} -@ {threads} -o {input}
        samtools index -b {input}
        picard MarkDuplicates -I {input} -O {output.rmdup} -M markdup.metrc.csv --REMOVE_DUPLICATES true
        bamToBed -split -bed12 -i {output.rmdup} > {output.Bed}
        """

rule bam2wig:
    input:
        bamsort = rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam",
        index = rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam.bai"
    output:
        bigwig = rawdata + "/BigWig_nor/{sample}.Forward.bw",
    params:
        genome_size = config["database"]["chrom_sizes"],
        prefix = rawdata + "/BigWig_nor/{sample}",
    shell:
        """
        bam2wig.py -i {input.bamsort} -s {params.genome_size} -o {params.prefix} --strand="1+-,1-+,2++,2--" -t 100000000
        """

rule htseq_count:
    input:
        bam = rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam",
        index = rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam.bai"
    output:
        rawdata+"/htseq_count/{sample}/{sample}_count.txt"
    params:
        Gtf=config["database"]["GTF"]
    threads: 64
    shell:
        """
        featureCounts -a {params.Gtf} -F GTF -o {output} \
        -T {threads} -p -B -C -s 2 -t exon -g gene_name \
        {input.bam}
        """
