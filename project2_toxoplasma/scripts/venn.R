# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-seq
# 4-way Venn diagram (ordered to match the paper)
# =============================================================================

.libPaths(c("Rlib", .libPaths()))
suppressPackageStartupMessages({ library(VennDiagram) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript venn.R day11_DET.csv day33_DET.csv output.pdf")

day11 <- read.csv(args[1], stringsAsFactors = FALSE)
day33 <- read.csv(args[2], stringsAsFactors = FALSE)
output_file <- args[3]

acute_up     <- day11$transcript_id[day11$log2FoldChange > 0]
acute_down   <- day11$transcript_id[day11$log2FoldChange < 0]
chronic_up   <- day33$transcript_id[day33$log2FoldChange > 0]
chronic_down <- day33$transcript_id[day33$log2FoldChange < 0]

# EL ORDEN DE ESTA LISTA DICTA LA POSICIÓN EN EL GRÁFICO
my_list <- list(
  Acute_upregulated     = acute_up,     # Arriba Izquierda
  Acute_downregulated   = acute_down,   # Abajo Izquierda
  Chronic_upregulated   = chronic_up,   # Arriba Derecha
  Chronic_downregulated = chronic_down  # Abajo Derecha
)

# Colores similares al paper (Azul, Verde, Rojo, Morado)
venn.diagram(
  x = my_list,
  filename = output_file,
  fill = c("#87CEEB", "#90EE90", "#FFB6C1", "#DDA0DD"),
  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.2,
  cat.pos = c(-20, 20, -20, 20),
  cat.dist = c(0.05, 0.05, 0.05, 0.05),
  main = "Differentially expressed transcripts"
)

shared <- Reduce(intersect, my_list)
write.csv(data.frame(transcript_id = shared), sub("\\..*$", "_shared.csv", output_file), row.names = FALSE)
