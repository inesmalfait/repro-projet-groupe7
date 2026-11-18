rule download_reads:
    output:
        r1 = "data/raw/fastq/{srr}_1.fastq.gz",
        r2 = "data/raw/fastq/{srr}_2.fastq.gz"
    threads: 4
    shell:
        """
        mkdir -p data/raw/fastq
        fasterq-dump --split-files --threads {threads} \
            --outdir data/raw/fastq {wildcards.srr}
        gzip data/raw/fastq/{wildcards.srr}_1.fastq
        gzip data/raw/fastq/{wildcards.srr}_2.fastq
        """
