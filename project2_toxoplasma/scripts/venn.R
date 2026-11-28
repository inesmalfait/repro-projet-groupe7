# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-seq
# 4-way Venn diagram (Base R only)
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
    stop("Usage: Rscript venn.R day11_DET.csv day33_DET.csv output.pdf")
}

day11_file <- args[1]
day33_file <- args[2]
output_file <- args[3]

# Leer tablas
day11 <- read.csv(day11_file, stringsAsFactors = FALSE)
day33 <- read.csv(day33_file, stringsAsFactors = FALSE)

# Crear los 4 conjuntos
acute_up   <- day11$transcript_id[day11$log2FoldChange > 0]
acute_down <- day11$transcript_id[day11$log2FoldChange < 0]
chronic_up   <- day33$transcript_id[day33$log2FoldChange > 0]
chronic_down <- day33$transcript_id[day33$log2FoldChange < 0]

# Crear PDF
pdf(output_file, width = 8, height = 8)
par(mar = c(1, 1, 1, 1))

plot(
    NA, xlim = c(-2.5, 2.5), ylim = c(-2.5, 2.5),
    asp = 1, axes = FALSE, xlab = "", ylab = "",
    main = "Differentially expressed transcripts (Day 11 vs Day 33)"
)

# Función para dibujar círculos
draw_circle <- function(x, y, r, col) {
    theta <- seq(0, 2 * pi, length.out = 300)
    lines(x + r * cos(theta), y + r * sin(theta), col = col, lwd = 3)
}

# Dibujar 4 círculos (Arriba: Up, Abajo: Down, Izquierda: Day 11, Derecha: Day 33)
draw_circle(-0.7,  0.7, 1.5, "#377EB8") # Acute UP (Azul)
draw_circle( 0.7,  0.7, 1.5, "#E41A1C") # Chronic UP (Rojo)
draw_circle(-0.7, -0.7, 1.5, "#4DAF4A") # Acute DOWN (Verde)
draw_circle( 0.7, -0.7, 1.5, "#984EA3") # Chronic DOWN (Morado)

# Etiquetas
text(-1.8, 1.8, "Acute_Up", col = "#377EB8", cex = 1.2, font = 2)
text( 1.8, 1.8, "Chronic_Up", col = "#E41A1C", cex = 1.2, font = 2)
text(-1.8, -1.8, "Acute_Down", col = "#4DAF4A", cex = 1.2, font = 2)
text( 1.8, -1.8, "Chronic_Down", col = "#984EA3", cex = 1.2, font = 2)

# Función auxiliar para contar intersecciones
count_intersect <- function(...) {
    length(Reduce(intersect, list(...)))
}

# Calcular los números
n_au_only <- length(setdiff(acute_up, c(acute_down, chronic_up, chronic_down)))
n_cu_only <- length(setdiff(chronic_up, c(acute_up, acute_down, chronic_down)))
n_ad_only <- length(setdiff(acute_down, c(acute_up, chronic_up, chronic_down)))
n_cd_only <- length(setdiff(chronic_down, c(acute_up, acute_down, chronic_up)))

# Escribir los números en los círculos (aproximación visual)
text(-1.2,  0.0, n_au_only, cex = 1.5) # Solo Acute Up
text( 1.2,  0.0, n_cu_only, cex = 1.5) # Solo Chronic Up
text(-1.2, -0.2, n_ad_only, cex = 1.5) # Solo Acute Down
text( 1.2, -0.2, n_cd_only, cex = 1.5) # Solo Chronic Down
text( 0.0,  0.0, "Intersection", cex = 1.2) # Centro (simplificado)

dev.off()

# Exportar el CSV que Snakemake necesita
shared <- intersect(day11$transcript_id, day33$transcript_id)
write.csv(
    data.frame(transcript_id = shared),
    sub(".pdf$", "_shared.csv", output_file),
    row.names = FALSE
)

message("Venn diagram generated at: ", output_file)
