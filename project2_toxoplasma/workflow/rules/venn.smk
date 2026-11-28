# Rule to automatically install the VennDiagram package if it is missing
rule install_venn_lib:
    output:
        directory("Rlib/VennDiagram")
    container:
        "containers/deseq2.sif"
    shell:
        """
        mkdir -p Rlib
        Rscript -e 'install.packages("VennDiagram", repos="https://cloud.r-project.org", lib="Rlib")'
        """

# Rule to generate the Venn diagram
rule venn:
    input:
        day11 = "results/differential_expression/DESeq2_day11_DET.csv",
        day33 = "results/differential_expression/DESeq2_day33_DET.csv",
        script = "scripts/venn.R",
        rlib = "Rlib/VennDiagram"  # This ensures the library is installed first
    output:
        png = "results/figures/venn_DET_day11_day33.png",
        shared = "results/figures/venn_DET_day11_day33_shared.csv"
    log:
        "logs/venn/venn.log"
    container:
        "containers/deseq2.sif"
    shell:
        """
        mkdir -p results/figures logs/venn

        Rscript {input.script} \
            {input.day11} \
            {input.day33} \
            {output.png} \
            > {log} 2>&1
        """
