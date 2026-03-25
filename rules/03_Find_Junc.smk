rule find_junc:
    input:
        rawdata + "/BigBed/{sample}/{sample}_Junction.bed"
    output:
        rawdata1 + "/{sample}/{sample}_final.txt" 
    params:
        Junc = rawdata1 + "/{sample}",
        Sample = "{sample}"
    shell:
        """
        bash scripts/Find_Junc.sh {input} {params.Junc} {params.Sample} 
        touch {output}
        """
