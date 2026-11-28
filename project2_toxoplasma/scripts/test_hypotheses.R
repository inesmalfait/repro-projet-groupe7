# =============================================================================
# Script para probar hipótesis y acercarse a los números del paper
# =============================================================================
suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
})

# 1. Leer metadatos
samples <- read.delim("config/samples.tsv", stringsAsFactors = FALSE)
files <- file.path("results/quantification", samples$run, "quant.sf")
names(files) <- samples$sample

# 2. Crear el mapa tx2gene desde el FASTA (para probar a nivel de GEN)
cat("Leyendo FASTA para crear mapa tx2gene (esto toma 10 segundos)...\n")
fasta_headers <- system("zcat data/reference/Mus_musculus.GRCm38.cdna.all.fa.gz | grep '^>'", intern = TRUE)
tx_ids <- sub(">([^ ]+).*", "\\1", fasta_headers)
gene_ids <- sub(".*gene:([^ ]+).*", "\\1", fasta_headers)
tx2gene <- data.frame(TXNAME = tx_ids, GENEID = gene_ids)

# Función para correr DESeq2 y contar
run_deseq <- function(timepoint, level = "transcript", padj_thresh = 0.05, logfc_thresh = 1.5) {
    sel <- samples[samples$timepoint == timepoint, ]
    sel_files <- files[sel$sample]
    
    # Importar (nivel transcript o gen)
    if (level == "transcript") {
        txi <- tximport(sel_files, type = "salmon", txOut = TRUE)
    } else {
        txi <- tximport(sel_files, type = "salmon", txOut = FALSE, tx2gene = tx2gene)
    }
    
    counts <- round(txi$counts)
    coldata <- data.frame(condition = factor(sel$condition, levels = c("control", "infected")), row.names = sel$sample)
    
    # Filtro básico
    keep <- rowSums(counts) >= 10
    counts <- counts[keep, ]
    
    dds <- DESeqDataSetFromMatrix(counts, coldata, ~ condition)
    dds <- DESeq(dds)
    res <- results(dds, contrast = c("condition", "infected", "control"))
    
    # Contar usando padj o pvalue
    if (padj_thresh == "pvalue") {
        up <- sum(!is.na(res$pvalue) & res$pvalue < 0.05 & res$log2FoldChange >= logfc_thresh)
        down <- sum(!is.na(res$pvalue) & res$pvalue < 0.05 & res$log2FoldChange <= -logfc_thresh)
    } else {
        up <- sum(!is.na(res$padj) & res$padj < padj_thresh & res$log2FoldChange >= logfc_thresh)
        down <- sum(!is.na(res$padj) & res$padj < padj_thresh & res$log2FoldChange <= -logfc_thresh)
    }
    return(c(Up = up, Down = down))
}

# --- EJECUCIÓN DE LAS PRUEBAS ---

cat("\n======================================================\n")
cat("PAPER: Acute (Day 11) -> Up: 169, Down: 139\n")
cat("PAPER: Chronic (Day 33) -> Up: 1288, Down: 165\n")
cat("======================================================\n\n")

cat("--- PRUEBA 1: Nivel TRANSCRITO, p-value < 0.05, |FC| >= 1.5 (Tu script actual) ---\n")
print(run_deseq("11", "transcript", "pvalue", 1.5))
print(run_deseq("33", "transcript", "pvalue", 1.5))

cat("\n--- PRUEBA 2: Nivel TRANSCRITO, padj < 0.05, |FC| >= 1.5 (Más estricto) ---\n")
print(run_deseq("11", "transcript", 0.05, 1.5))
print(run_deseq("33", "transcript", 0.05, 1.5))

cat("\n--- PRUEBA 3: Nivel GEN (txOut=FALSE), p-value < 0.05, |FC| >= 1.5 ---\n")
print(run_deseq("11", "gene", "pvalue", 1.5))
print(run_deseq("33", "gene", "pvalue", 1.5))

cat("\n--- PRUEBA 4: Nivel GEN (txOut=FALSE), padj < 0.05, |FC| >= 1.5 ---\n")
print(run_deseq("11", "gene", 0.05, 1.5))
print(run_deseq("33", "gene", 0.05, 1.5))

cat("\n--- PRUEBA 5: Nivel TRANSCRITO, padj < 0.05, |FC| >= 2.0 (Cambio más drástico) ---\n")
print(run_deseq("11", "transcript", 0.05, 2.0))
print(run_deseq("33", "transcript", 0.05, 2.0))
