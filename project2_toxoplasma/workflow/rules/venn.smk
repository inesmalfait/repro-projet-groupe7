
rule venn:
    input:
        day11 = "results/differential_expression/DESeq2_day11_DET.csv",
        day33 = "results/differential_expression/DESeq2_day33_DET.csv"
    output:
        pdf = "results/figures/venn_DET_day11_day33.pdf",
        shared = "results/figures/venn_DET_day11_day33_shared.csv"
    params:
        script = "scripts/venn.R"
    log:
        "logs/venn/venn.log"
    container:
        "containers/deseq2.sif"
    shell:
        """
        mkdir -p results/figures logs/venn

        Rscript {params.script} \
            {input.day11} \
            {input.day33} \
            {output.pdf} \
            > {log} 2>&1
        """
