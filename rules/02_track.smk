rule bamTobigWig:
    input:
        rawdata+"/BigBed/{sample}/{sample}.bed"
    output:
        Minus_bw = rawdata+"/BigWig/{sample}/{sample}_minus.bw",
        Minus = temp(rawdata+"/BigWig/{sample}/{sample}_minus.bedGraph"),
        Bed_sort = temp(rawdata+"/BigBed/{sample}/{sample}_sort.bed"),
        Bed_strand1 = temp(rawdata+"/BigBed/{sample}/Temp_{sample}_strand1.bed"),
        Bed_strand2 = temp(rawdata+"/BigBed/{sample}/Temp_{sample}_strand2.bed"),
        Plus = temp(rawdata+"/BigWig/{sample}/{sample}_plus.bedGraph"),
        Plus_bw = rawdata+"/BigWig/{sample}/{sample}_plus.bw",
        Bed_final = temp(rawdata+"/BigBed/{sample}/Temp_{sample}_final.bed"),
    params:
        Genome = config["database"]["chrom_sizes"],
        BigWigDir = rawdata+"/BigWig/{sample}",
        BigBedDir = rawdata+"/BigBed/{sample}",
    shell:
        """
        mkdir -p {params.BigWigDir}
        mkdir -p {params.BigBedDir}
        awk '$4~/[1]$/ {{print $0}}' {input} | sed 's/+/minus/g' | sed 's/-/plus/g' | sed 's/plus/+/g' | sed 's/minus/-/g' > {output.Bed_strand1}
        awk '$4~/[2]$/ {{print $0}}' {input} > {output.Bed_strand2}
        cat {output.Bed_strand1} {output.Bed_strand2} > {output.Bed_final}
        sort -T ./ -k 1,1 {output.Bed_final} > {output.Bed_sort}
        bedtools genomecov -split -i {output.Bed_sort} -g {params.Genome} -bg -strand + > {output.Plus}
        bedtools genomecov -split -i {output.Bed_sort} -g {params.Genome} -bg -strand - > {output.Minus}
        bedGraphToBigWig {output.Plus} {params.Genome} {output.Plus_bw}
        bedGraphToBigWig {output.Minus} {params.Genome} {output.Minus_bw}
        """

rule bamTobigWig_Junction:
    input:
        rawdata+"/BigBed/{sample}/{sample}.bed"
    output:
        Minus_bw = rawdata+"/BigWig/{sample}/{sample}_Junction_minus.bw",
        Bed_Junction = rawdata+"/BigBed/{sample}/{sample}_Junction.bed",
        Minus = temp(rawdata+"/BigWig/{sample}/{sample}_Junction_minus.bedGraph"),
        Bed_sort = temp(rawdata+"/BigBed/{sample}/{sample}_Junction_sort.bed"),
        Bed_strand1 = temp(rawdata+"/BigBed/{sample}/Temp_{sample}_Junction_strand1.bed"),
        Bed_strand2 = temp(rawdata+"/BigBed/{sample}/Temp_{sample}_Junction_strand2.bed"),
        Plus = temp(rawdata+"/BigWig/{sample}/{sample}_Junction_plus.bedGraph"),
        Plus_bw = rawdata+"/BigWig/{sample}/{sample}_Junction_plus.bw",
        Bed_final = temp(rawdata+"/BigBed/{sample}/Temp_{sample}_Junction_final.bed")
    params:
        Genome = config["database"]["chrom_sizes"],
    shell:
        """
        awk '$10>1{{print $0}}' {input} > {output.Bed_Junction}
        awk '$4~/[1]$/ {{print $0}}' {output.Bed_Junction} | sed 's/+/minus/g' | sed 's/-/plus/g' | sed 's/plus/+/g' | sed 's/minus/-/g' > {output.Bed_strand1}
        awk '$4~/[2]$/ {{print $0}}' {output.Bed_Junction} > {output.Bed_strand2}
        cat {output.Bed_strand1} {output.Bed_strand2} > {output.Bed_final}
        sort -T ./ -k 1,1 {output.Bed_final} > {output.Bed_sort}
        bedtools genomecov -split -i {output.Bed_sort} -g {params.Genome} -bg -strand + > {output.Plus}
        bedtools genomecov -split -i {output.Bed_sort} -g {params.Genome} -bg -strand - > {output.Minus}
        bedGraphToBigWig {output.Plus} {params.Genome} {output.Plus_bw}
        bedGraphToBigWig {output.Minus} {params.Genome} {output.Minus_bw}
        """
