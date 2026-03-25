rule merge_SE:
    input:
        KD1 = rawdata+"/SE/{sample}-1/{sample}-1_SE.txt",
        KD2 = rawdata+"/SE/{sample}-2/{sample}-2_SE.txt",
    output:
        rawdata+"/SE/{sample}-merge/{sample}_SE.txt"
    params:
        Dir = rawdata+"/SE/{sample}-merge",
        NC1 = rawdata+"/SE/NC1/NC1_SE.txt",
        NC2 = rawdata+"/SE/NC2/NC2_SE.txt"
    shell:
        """
        mkdir -p {params.Dir}
        paste {input.KD1} {input.KD2} {params.NC1} {params.NC2} | \
        awk '{{print $1"\\t"$2"\\t"$3"\\t"$4"\\t"$5"\\t"$25"\\t"$50"\\t"$75"\\t"$100}}' > {output}
        """ 

rule merge_JC_SE:
    input:
        SE = rawdata+"/SE/{sample}-merge/{sample}_SE.txt",
        JC3 = rawdata+"/JC/{sample}-merge/{sample}-3ss_split_padj.txt",
        JC5 = rawdata+"/JC/{sample}-merge/{sample}-5ss_split_padj.txt"
    output:
        JCSE3 = rawdata+"/JC/{sample}-merge/{sample}-3ss_SE.txt",
        JCSE5 = rawdata+"/JC/{sample}-merge/{sample}-5ss_SE.txt"
    shell:
        """
        python scripts/snake06_1_merge_JC_SE_3ss.py {input.JC3} {input.SE} {output.JCSE3}
        sed -i '1s/0\\t0\\t0\\t0$/SE_KD1\\tSE_KD2\\tSE_NC1\\tSE_NC2/' {output.JCSE3}
        python scripts/snake06_1_merge_JC_SE_5ss.py {input.JC5} {input.SE} {output.JCSE5}
        sed -i '1s/0\\t0\\t0\\t0$/SE_KD1\\tSE_KD2\\tSE_NC1\\tSE_NC2/' {output.JCSE5} 
        """
