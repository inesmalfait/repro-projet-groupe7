
rule trimming:
    input:
        r1 = "data/raw/fastq/{srr}_1.fastq.gz",
        r2 = "data/raw/fastq/{srr}_2.fastq.gz"
    output:
        r1_paired = "results/trimmed/{srr}_1.paired.fastq.gz",
        r1_unpaired = "results/trimmed/{srr}_1.unpaired.fastq.gz",
        r2_paired = "results/trimmed/{srr}_2.paired.fastq.gz",
        r2_unpaired = "results/trimmed/{srr}_2.unpaired.fastq.gz"
    threads: 4
    params:
        # Assumption: Illumina TruSeq adapters.
        # This file must be available inside the Trimmomatic container.
        adapters = "/path/to/TruSeq3-PE.fa"
    log:
        "logs/trimmomatic/{srr}.log"
    container:
        "containers/trimmomatic.sif"
    shell:
        """
        mkdir -p results/trimmed logs/trimmomatic

        trimmomatic PE \
            -threads {threads} \
            -phred33 \
            {input.r1} {input.r2} \
            {output.r1_paired} {output.r1_unpaired} \
            {output.r2_paired} {output.r2_unpaired} \
            ILLUMINACLIP:{params.adapters}:2:30:10 \
            LEADING:3 \
            TRAILING:3 \
            SLIDINGWINDOW:4:15 \
            MINLEN:25 \
            2> {log}
        """
