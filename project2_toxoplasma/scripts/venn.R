
# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-seq
# Venn diagram: DET overlap between day 11 and day 33
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
    stop("Usage: Rscript venn.R day11_DET.csv day33_DET.csv output.pdf")
}

day11_file <- args[1]
day33_file <- args[2]
output_file <- args[3]

# Read DET tables
day11 <- read.csv(day11_file, stringsAsFactors = FALSE)
day33 <- read.csv(day33_file, stringsAsFactors = FALSE)

# Extract transcript IDs
set11 <- unique(day11$transcript_id)
set33 <- unique(day33$transcript_id)

# Compute intersections
only11 <- length(setdiff(set11, set33))
only33 <- length(setdiff(set33, set11))
intersection <- length(intersect(set11, set33))

# Circle coordinates
theta <- seq(0, 2 * pi, length.out = 300)

x11 <- -0.65 + cos(theta)
y11 <- sin(theta)

x33 <- 0.65 + cos(theta)
y33 <- sin(theta)

# Generate PDF
pdf(output_file, width = 7, height = 6)

plot(
    NA,
    xlim = c(-2, 2),
    ylim = c(-1.6, 1.6),
    asp = 1,
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = "Differentially expressed transcripts"
)

# Draw circles
lines(x11, y11, col = "#377EB8", lwd = 3)
lines(x33, y33, col = "#E41A1C", lwd = 3)

# Set counts
text(-1.1, 0, only11, cex = 1.5)
text(0, 0, intersection, cex = 1.5)
text(1.1, 0, only33, cex = 1.5)

# Labels
text(-0.65, 1.25, "Day 11", col = "#377EB8", cex = 1.2)
text(0.65, 1.25, "Day 33", col = "#E41A1C", cex = 1.2)

dev.off()

# Export the transcript IDs for the overlap
shared <- intersect(set11, set33)

write.csv(
    data.frame(transcript_id = shared),
    sub(".pdf$", "_shared.csv", output_file),
    row.names = FALSE
)

message("Day 11 only: ", only11)
message("Day 33 only: ", only33)
message("Shared: ", intersection)
