rule download_reads:
    output:
        r1 = "data/raw/fastq/{srr}_1.fastq.gz"
    threads: 4
    shell:
        """
        cd data/raw/fastq
        fasterq-dump --split-files --threads {threads} {wildcards.srr}
        gzip {wildcards.srr}*.fastq
        """
