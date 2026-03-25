rule DEG:
    input:
        KD1 = rawdata + "/htseq_count/{sample}-1/{sample}-1_count.txt",
        KD2 = rawdata + "/htseq_count/{sample}-2/{sample}-2_count.txt",
        NC1 = rawdata + "/htseq_count/NC1/NC1_count.txt",
        NC2 = rawdata + "/htseq_count/NC2/NC2_count.txt",
    output:
        rawdata + "/Table/{sample}/{sample}_all.csv",
    params:
        DEG = rawdata + "/Table/{sample}/{sample}_DEG.csv",
        GOuptxt = rawdata + "/Table/{sample}/{sample}_GO_up.txt",
        KEGGuptxt  = rawdata + "/Table/{sample}/{sample}_KEGG_up.txt",
        GOdowntxt = rawdata + "/Table/{sample}/{sample}_GO_down.txt",
        KEGGdowntxt  = rawdata + "/Table/{sample}/{sample}_KEGG_down.txt",
        TableDir = rawdata + "/Table/{sample}"
    script:
        "../scripts/snake07_1_DEG_fiter.R"

rule sel_MS:
    input:
        ss3 = rawdata + "/JC/{sample}-merge/{sample}-3ss_SE.txt",
        ss5 = rawdata + "/JC/{sample}-merge/{sample}-5ss_SE.txt",
    output:
        ss3 = rawdata + "/JC/{sample}-merge/{sample}_3ss_exonSD.txt",
        ss5 = rawdata + "/JC/{sample}-merge/{sample}_5ss_exonSD.txt",
    params:
        ss3 = rawdata + "/JC/{sample}-merge/{sample}_3ss_IntronSD.txt",
        ss5 = rawdata + "/JC/{sample}-merge/{sample}_5ss_IntronSD.txt",
        ss3_1 = rawdata + "/JC/{sample}-merge/{sample}_3ss_AllSD.txt",
        ss5_1 = rawdata + "/JC/{sample}-merge/{sample}_5ss_AllSD.txt",
        RBP = lambda wildcards: '{1}_{0}'.format(wildcards.sample.split("_")[3], wildcards.sample.split("_")[2]) if len(wildcards.sample.split("_")) > 3 else wildcards.sample
    script:
        "../scripts/snake07_2_filter.R"
