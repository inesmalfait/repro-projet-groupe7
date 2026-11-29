# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-seq
# 4-way Venn diagram (matching the original paper layout)
# =============================================================================

.libPaths(c("Rlib", .libPaths()))
suppressPackageStartupMessages({ library(VennDiagram) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript venn.R day11_DET.csv day33_DET.csv output.png")

day11 <- read.csv(args[1], stringsAsFactors = FALSE)
day33 <- read.csv(args[2], stringsAsFactors = FALSE)
output_file <- args[3]

acute_up     <- day11$transcript_id[day11$log2FoldChange > 0]
acute_down   <- day11$transcript_id[day11$log2FoldChange < 0]
chronic_up   <- day33$transcript_id[day33$log2FoldChange > 0]
chronic_down <- day33$transcript_id[day33$log2FoldChange < 0]

my_list <- list(
  Acute_upregulated     = acute_up,     # 1. exterior izquierda
  Chronic_downregulated = chronic_down, # 2. exterior derecha
  Acute_downregulated   = acute_down,   # 3. interior izquierda
  Chronic_upregulated   = chronic_up    # 4. interior derecha
)

venn.diagram(
  x = my_list,
  filename = output_file,
  category.names = c("Acute_upregulated", "Chronic_downregulated",
                     "Acute_downregulated", "Chronic_upregulated"),
  fill = c("#87CEEB",   # Acute up     (azul)
           "#90EE90",   # Chronic down (verde)
           "#F0E68C",   # Acute down   (amarillo)
           "#F08080"),  # Chronic up   (rojo)

  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.2,
  main = "Differentially expressed transcripts (Day 11 vs Day 33)",
  main.cex = 1.5,
  width = 1500, height = 1500, resolution = 150
)

shared <- Reduce(intersect, my_list)
write.csv(data.frame(transcript_id = shared), sub("\\..*$", "_shared.csv", output_file), row.names = FALSE)

message("Venn diagram generated successfully.")
