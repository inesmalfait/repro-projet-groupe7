
rule trimming:
    input:
        r1 = "data/raw/fastq/{srr}_1.fastq.gz",
        r2 = "data/raw/fastq/{srr}_2.fastq.gz",
        adapters = "containers/adapters/TruSeq3-PE.fa"
    output:
        r1_paired = "results/trimmed/{srr}_1.paired.fastq.gz",
        r1_unpaired = "results/trimmed/{srr}_1.unpaired.fastq.gz",
        r2_paired = "results/trimmed/{srr}_2.paired.fastq.gz",
        r2_unpaired = "results/trimmed/{srr}_2.unpaired.fastq.gz"
    threads: 4
    log:
        "logs/trimmomatic/{srr}.log"
    container:
        "https://zenodo.org/record/22145522/files/trimmomatic_0.39.0.img"
    shell:
        """
        mkdir -p results/trimmed logs/trimmomatic

        trimmomatic PE \
            -threads {threads} \
            -phred33 \
            {input.r1} {input.r2} \
            {output.r1_paired} {output.r1_unpaired} \
            {output.r2_paired} {output.r2_unpaired} \
            ILLUMINACLIP:{input.adapters}:2:30:10 \
            LEADING:3 \
            TRAILING:3 \
            SLIDINGWINDOW:4:15 \
            MINLEN:25 \
            2> {log}
        """

