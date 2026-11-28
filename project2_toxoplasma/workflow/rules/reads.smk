
rule download_reads:
    output:
        r1 = "data/raw/fastq/{srr}_1.fastq.gz",
        r2 = "data/raw/fastq/{srr}_2.fastq.gz"
    threads: 4
    log:
        "logs/sra/{srr}.log"
    container:
        "https://zenodo.org/record/10894351/files/sratoolkit_3.1.0.img"
    shell:
        """
        mkdir -p data/raw/fastq logs/sra

        fasterq-dump \
            --split-files \
            --threads {threads} \
            --outdir data/raw/fastq \
            {wildcards.srr} \
            2> {log}

        gzip data/raw/fastq/{wildcards.srr}_1.fastq
        gzip data/raw/fastq/{wildcards.srr}_2.fastq
        """

