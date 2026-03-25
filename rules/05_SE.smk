rule featurecount:
    input:
        rawdata+"/Mapping/{sample}/{sample}_Aligned.out.bam"
    output:
        Exon = temp(rawdata+"/featurecount/{sample}/{sample}_exon_count.txt"),
        Intron = temp(rawdata+"/featurecount/{sample}/{sample}_intron_count.txt")
    params:
        SAF1 = config["database"]["exon_saf"],
        SAF2 = config["database"]["intron_saf"]
    threads: 60
    shell:
        """
        featureCounts -a {params.SAF1} -F SAF -o {output.Exon} \
        -T {threads} -p -C -O -s 2 -f \
        {input}
        featureCounts -a {params.SAF2} -F SAF -o {output.Intron} \
        -T {threads} -p -C -O -s 2 -f  \
        {input}
        """
        
rule RPKM:
    input:
        Exon = rawdata+"/featurecount/{sample}/{sample}_exon_count.txt",
        Intron = rawdata+"/featurecount/{sample}/{sample}_intron_count.txt" 
    output:
        Exon = temp(rawdata+"/featurecount/{sample}/{sample}_exon_RPKM.txt"),
        Intron = rawdata+"/featurecount/{sample}/{sample}_intron_RPKM.txt"
    params:
        Exon = rawdata+"/featurecount/{sample}/{sample}_exon_count.txt.summary",
        Intron = rawdata+"/featurecount/{sample}/{sample}_intron_count.txt.summary"
    shell:
        """
        value=$(awk 'NR==2 {{print $2}}' {params.Exon})
        awk 'NR > 2 {{print $0"\\t"($7*10^3*10^6)/("'$value'"*$6)}}' {input.Exon} > {output.Exon}
        value1=$(awk 'NR==2 {{print $2}}' {params.Intron})
        awk 'NR > 2 {{print $0"\\t"($7*10^3*10^6)/("'$value1'"*$6)}}' {input.Intron} > {output.Intron}
        """ 

rule SE:
    input:
        Exon = rawdata+"/featurecount/{sample}/{sample}_exon_RPKM.txt",
        Intron = rawdata+"/featurecount/{sample}/{sample}_intron_RPKM.txt"
    output:
        SE = rawdata+"/SE/{sample}/{sample}_SE.txt"
    shell:
        """
        python scripts/snake05_1_SE.py {input.Exon} {input.Intron} {output.SE}
        """ 
