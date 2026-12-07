
rule salmon_index:
    input:
        cdna = "data/reference/Mus_musculus.GRCm38.cdna.all.fa.gz"
    output:
        index = directory("data/processed/salmon_index")
    params:
        kmer = 31
    threads: 4
    log:
        "logs/salmon/index.log"
    container:
        "https://zenodo.org/record/22144681/files/salmon_1.2.0.img"
    shell:
        """
        mkdir -p logs/salmon data/processed

        salmon index \
            -t {input.cdna} \
            -i {output.index} \
            -k {params.kmer} \
            -p {threads} \
            2> {log}
        """


rule salmon_quant:
    input:
        index = "data/processed/salmon_index",
        r1 = "results/trimmed/{srr}_1.paired.fastq.gz",
        r2 = "results/trimmed/{srr}_2.paired.fastq.gz"
    output:
        quant = "results/quantification/{srr}/quant.sf"
    threads: 4
    log:
        "logs/salmon/{srr}.log"
    container:
        "https://zenodo.org/record/22144681/files/salmon_1.2.0.img"
    shell:
        """
        mkdir -p results/quantification/{wildcards.srr} logs/salmon

        salmon quant \
            -i {input.index} \
            -l A \
            -1 {input.r1} \
            -2 {input.r2} \
            --validateMappings \
            -p {threads} \
            -o results/quantification/{wildcards.srr} \
            2> {log}
        """
