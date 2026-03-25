# Alternative Splicing Analysis Pipeline

This pipeline is designed to analyze alternative splicing events from RNA-seq data. It processes raw FASTQ files through quality control, mapping, junction discovery, and differential expression/splicing analysis.

## Prerequisites

The pipeline requires the following tools to be installed and available in your PATH:
- Snakemake
- FastQC
- Cutadapt
- Bowtie2
- STAR
- Samtools
- Picard
- bedtools
- UCSC tools (bedGraphToBigWig)
- featureCounts (Subread package)
- rMATS
- Python 3 (with pandas, numpy)
- R (with DESeq2, clusterProfiler, ggplot2, tidyverse)

## Project Structure

```
pipeline_release/
├── Snakefile           # Main Snakemake workflow file
├── config.yaml         # Configuration file for paths and parameters
├── README.md           # Detailed usage instructions
├── database/           # Included custom reference files
│   ├── Unit_3ss_uniq_chrXX_nonoverlap.txt
│   └── Unit_5ss_uniq_chrXX_nonoverlap.txt
├── rules/              # Snakemake rules broken down by step
│   ├── 01_build_index.smk
│   ├── 02_track.smk
│   ├── 03_Find_Junc.smk
│   ├── 04_merge_annotation.smk
│   ├── 05_SE.smk
│   ├── 06_merge_JC_SE.smk
│   └── 07_DEG_filter.smk
└── scripts/            # Custom Python, R, and Bash scripts used in the pipeline
```

## Setup and Configuration

1. **Prepare your data**: Place your raw FASTQ files in the directory specified by `rawdata1` in `config.yaml`. The files should be named `{sample}_R1.fq.gz` and `{sample}_R2.fq.gz`.

2. **Update `config.yaml`**:
   - Update the `samples` list with your sample names.
   - Set `rawdata` to your desired output directory.
   - Set `rawdata1` to the directory containing your raw data.
   - Update the paths under `database` to point to your reference genome, GTF, and index files.
   - Update the path to the rMATS executable under `tools`.

3. **Database Files Required**:
   - rRNA Bowtie2 index (for filtering rRNA)
   - STAR genome index
   - GTF annotation file
   - Chromosome sizes file
   - Exon and Intron SAF files (for featureCounts)
   - Exon unit database files (for junction annotation, included in `database/` directory)

## Running the Pipeline

To run the entire pipeline, execute the following command from the `pipeline_release` directory:

```bash
snakemake --cores <number_of_cores>
```

To run a specific step or generate a specific output file, specify the target file:

```bash
snakemake --cores <number_of_cores> path/to/desired/output/file
```

## Pipeline Steps

1. **01_build_index**: Quality control (FastQC), adapter trimming (Cutadapt), rRNA removal (Bowtie2), mapping (STAR), and read counting (featureCounts).
2. **02_track**: Generation of BigWig tracks for visualization.
3. **03_Find_Junc**: Discovery of splice junctions from mapped reads.
4. **04_merge_annotation**: Merging and annotating discovered junctions, calculating p-values using rMATS.
5. **05_SE**: Calculating Splicing Efficiency (SE) based on exon and intron read counts.
6. **06_merge_JC_SE**: Merging junction counts with splicing efficiency data.
7. **07_DEG_filter**: Differential expression analysis (DESeq2), GO/KEGG enrichment, and filtering of mis-splicing events.
