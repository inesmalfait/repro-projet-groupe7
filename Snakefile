# Snakefile

# SRR numbers for persisters and controls found under SRA accession SRP227811
SAMPLES = ["SRR10379721", "SRR10379722", "SRR10379723", 
           "SRR10379724", "SRR10379725", "SRR10379726"]

rule all:
    input:
        expand("results/trimmed/{sample}.trimmed.fastq.gz", sample=SAMPLES),
        "results/genome/reference.fasta",
        "results/genome/reference.gff",
        "results/index/reference_index.1.ebwt"

rule download_sra:
    output:
        "results/raw/{sample}.fastq.gz"
    threads: 4
    # Use container (placeholder)
    singularity:
        "docker://damona/sratoolkit:latest" 
    shell:
        # Uses fasterq-dump --threads and --progress, followed by gzip
        """
        fasterq-dump --threads {threads} --progress {wildcards.sample} -O results/raw/
        gzip results/raw/{wildcards.sample}.fastq
        """

rule trim_reads:
    input:
        "results/raw/{sample}.fastq.gz"
    output:
        "results/trimmed/{sample}.trimmed.fastq.gz"
    # Load cutadapt 1.11 (placeholder)
    singularity:
        "docker://damona/cutadapt:1.11" 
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
    # Load Bowtie 0.12.7 (placeholder)
    singularity:
        "docker://damona/bowtie:0.12.7" 
    shell:
        # Uses bowtie-build on the full genome fasta file
        """
        mkdir -p results/index/
        bowtie-build {input} {params.prefix}
        """