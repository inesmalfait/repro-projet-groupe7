rule deseq2:
    input:
        samples = "config/samples.tsv",
        script = "scripts/deseq2.R",
        quantifications = expand(
            "results/quantification/{srr}/quant.sf",
            srr=SAMPLES
        )
    output:
        day11_all = "results/differential_expression/DESeq2_day11_all.csv",
        day11_det = "results/differential_expression/DESeq2_day11_DET.csv",
        day11_rds = "results/differential_expression/DESeq2_day11.rds",
        day33_all = "results/differential_expression/DESeq2_day33_all.csv",
        day33_det = "results/differential_expression/DESeq2_day33_DET.csv",
        day33_rds = "results/differential_expression/DESeq2_day33.rds"
    log:
        "logs/deseq2/deseq2.log"
    container:
        "docker://getwilds/deseq2:1.40.2"
    shell:
        """
        mkdir -p results/differential_expression logs/deseq2

        Rscript {input.script} \
            {input.samples} \
            results/quantification \
            results/differential_expression \
            > {log} 2>&1
        """
