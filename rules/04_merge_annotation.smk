rule merge_annotation:
    input:
        KD1 = rawdata1 + "/{sample}/{sample}_3ss.txt"
    output:
        temp(rawdata1 + "/{sample}_final.txt")
    shell:
        """
        bash scripts/snake04_merge_annotation.sh {input.KD1}
        touch {output}
        """
