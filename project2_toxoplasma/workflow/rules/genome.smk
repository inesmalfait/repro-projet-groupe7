rule download_genome:
    output:
        genome = "data/reference/Mus_musculus.GRCm38.dna.toplevel.fa.gz",
        gff3   = "data/reference/Mus_musculus.GRCm38.100.gff3.gz",
        cdna   = "data/reference/Mus_musculus.GRCm38.cdna.all.fa.gz"
    params:
        base = "https://ftp.ensembl.org/pub/release-100"
    log:
        "logs/reference/download.log"
    shell:
        """
        mkdir -p data/reference logs/reference
        exec 2> {log}

        wget -q -O {output.genome} {params.base}/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.toplevel.fa.gz
        wget -q -O {output.gff3}   {params.base}/gff3/mus_musculus/Mus_musculus.GRCm38.100.gff3.gz
        wget -q -O {output.cdna}   {params.base}/fasta/mus_musculus/cdna/Mus_musculus.GRCm38.cdna.all.fa.gz
        """
