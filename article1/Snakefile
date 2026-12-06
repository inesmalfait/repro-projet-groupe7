# Snakefile

# SRR numbers for persisters and controls found under SRA accession SRP227811
SAMPLES = ["SRR10379721", "SRR10379722", "SRR10379723", 
           "SRR10379724", "SRR10379725", "SRR10379726"]

rule all:
    input:
        "results/deseq2/deseq2_results.csv",
        "results/plots/fig3c_ma_translation.pdf",
        "results/plots/supp_fig3_ma_all.pdf"

rule download_sra:
    output:
        "results/raw/{sample}.fastq.gz"
    threads: 2
    container:
        "https://zenodo.org/record/10894351/files/sratoolkit_3.1.0.img" 
    shell:
        """
        fasterq-dump --threads {threads} --temp /tmp/{wildcards.sample} --progress {wildcards.sample} -O results/raw/
        gzip -f results/raw/{wildcards.sample}.fastq
        """

rule trim_reads:
    input:
        "results/raw/{sample}.fastq.gz"
    output:
        "results/trimmed/{sample}.trimmed.fastq.gz"
    container:
        "https://zenodo.org/records/24558817/files/cutadapt_1.11.img"
    shell:
        # Quality threshold
        """
        cutadapt -q 20 -m 25 -a AGATCGGAAGAGC -o {output} {input}
        """

rule download_genome:
    output:
        "results/genome/reference.fasta"
    shell:
        # Pull genome fasta
        """
        wget -q -O {output} "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CP000253.1&rettype=fasta"
        """

rule download_annotation:
    output:
        "results/genome/reference.gff"
    shell:
        # Pull genome annotations
        """
        wget -O {output} "https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?db=nuccore&report=gff3&id=CP000253.1"
        """

rule index_genome:
    input:
        "results/genome/reference.fasta"
    output:
        # Track the first index file to confirm completion
        "results/index/reference_index.1.ebwt"
    params:
        prefix="results/index/reference_index"
    container:
        "https://zenodo.org/records/24558817/files/bowtie_0.12.7.img"
    shell:
        """
        mkdir -p results/index/
        bowtie-build {input} {params.prefix}
        """

rule mapping:
    input:
        fastq="results/trimmed/{sample}.trimmed.fastq.gz",
        index="results/index/reference_index.1.ebwt",
    output:
        temp("results/mapped/{sample}.sam")
    params:
        index_prefix="results/index/reference_index"
    threads: 4
    container:
        "https://zenodo.org/records/24558817/files/bowtie_0.12.7.img"
    shell:
        """
        mkdir -p results/mapped
        bowtie -p {threads} -S {params.index_prefix} <(gunzip -c {input.fastq}) > {output}
        """

rule sort_index_bam:
    input:
        "results/mapped/{sample}.sam"
    output:
        bam="results/mapped/{sample}.sorted.bam",
        bai="results/mapped/{sample}.sorted.bam.bai",
    threads: 4
    container:
        "https://zenodo.org/record/7987999/files/samtools_1.17_minimap2_2.24.0.img"
    shell:
        """
        samtools sort -@ {threads} -o {output.bam} {input}
        samtools index {output.bam}
        """

rule count_reads:
    input:
        bams=expand("results/mapped/{sample}.sorted.bam", sample=SAMPLES),
        bais=expand("results/mapped/{sample}.sorted.bam.bai", sample=SAMPLES),
        gff="results/genome/reference.gff",
    output:
        "results/counts/counts.txt"
    threads: 4
    container:
        "https://zenodo.org/records/24558817/files/subread_1.4.6-p3.img"
    shell:
        """
        featureCounts -t gene -g ID -s 1 -F GTF -T {threads} -a {input.gff} -o {output} {input.bams}
        """

rule download_kegg_brite:
    output:
        "results/annotations/kegg_sao00001.keg"
    shell:
        """
        wget -O {output} "https://rest.kegg.jp/get/br:sao00001"
        """

rule download_uniprot:
    output:
        "results/annotations/uniprot_nctc8325.tsv"
    shell:
        """
        wget -O {output} "https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=%28proteome%3AUP000008816%29&fields=gene_oln%2Cgene_primary%2Cgene_names"
        """

rule DE_analysis:
    input:
        counts="results/counts/counts.txt",
        gff="results/genome/reference.gff",
        kegg="results/annotations/kegg_sao00001.keg",
        uniprot="results/annotations/uniprot_nctc8325.tsv",
        script="scripts/deseq2_analysis.R",
    output:
        csv="results/deseq2/deseq2_results.csv",
        fig3c="results/plots/fig3c_ma_translation.pdf",
        supp3="results/plots/supp_fig3_ma_all.pdf",
        supp3_shrunk="results/plots/supp_fig3_ma_all_shrunk.pdf",
    container:
        "https://zenodo.org/records/24558817/files/deseq2_1.16.img"
    shell:
        """
        Rscript {input.script} {input.counts} {input.gff} {input.kegg} {input.uniprot} {output.csv} {output.fig3c} {output.supp3} {output.supp3_shrunk}
        """