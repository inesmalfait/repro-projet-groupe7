#!/usr/bin/env Rscript
# scripts/deseq2_analysis.R
# Differential expression analysis and MA-plots
# Reproduces Peyrusson et al. (2020) Fig. 3c and Supp. Fig. 3

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) {
  stop(paste(
    "Usage: Rscript deseq2_analysis.R <counts.txt> <reference.gff>",
    "<kegg_sao00001.keg> <uniprot.tsv> <out_csv> <out_fig3c.pdf> <out_supp3.pdf>",
    "<out_supp3_shrunk.pdf>"
  ))
}

counts_file  <- args[1]
gff_file     <- args[2]
kegg_file    <- args[3]
uniprot_file <- args[4]
out_csv      <- args[5]
out_fig3c    <- args[6]
out_supp3    <- args[7]
out_supp3_shrunk <- args[8]

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_fig3c), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_supp3), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_supp3_shrunk), recursive = TRUE, showWarnings = FALSE)

# Load featureCounts matrix and map SRR runs to experimental conditions
counts_raw <- read.delim(
  counts_file,
  comment.char = "#",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

sample_meta <- data.frame(
  sample = c("SRR10379721", "SRR10379722", "SRR10379723",
                "SRR10379724", "SRR10379725", "SRR10379726"),
  condition = c("persister", "persister", "persister",
                "control",   "control",   "control"),
  stringsAsFactors = FALSE
)
# Set "control" as reference so positive log2FC = upregulated in persisters
sample_meta$condition <- factor(sample_meta$condition,
                                levels = c("control", "persister"))
rownames(sample_meta) <- sample_meta$sample

sample_col_idx <- sapply(sample_meta$sample, function(srr) {
  idx <- grep(srr, colnames(counts_raw), fixed = TRUE)
  if (length(idx) != 1) {
    stop(paste("Could not uniquely match count column for sample:", srr))
  }
  idx
})

count_mat <- as.matrix(counts_raw[, sample_col_idx, drop = FALSE])
rownames(count_mat) <- counts_raw$Geneid
colnames(count_mat) <- sample_meta$sample
storage.mode(count_mat) <- "integer"

# Run DESeq2
dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = sample_meta,
  design = ~ condition
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", "persister", "control"),
  alpha = 0.05,
  independentFiltering = TRUE,
  pAdjustMethod = "BH"
)

res_shrunk <- lfcShrink(
  dds,
  contrast = c("condition", "persister", "control"),
  res = res
)

res_df <- as.data.frame(res)
res_df$Geneid <- rownames(res_df)
res_df$significant <- !is.na(res_df$padj) & res_df$padj < 0.05
res_df$log2FoldChange_shrunk <- res_shrunk[rownames(res_df), "log2FoldChange"]

cat("Total genes tested:", nrow(res_df), "\n")
cat("Differentially expressed genes (padj < 0.05):", sum(res_df$significant), "\n")
cat("  Up-regulated in persisters:  ", sum(res_df$significant & res_df$log2FoldChange > 0), "\n")
cat("  Down-regulated in persisters:", sum(res_df$significant & res_df$log2FoldChange < 0), "\n")

# Parse GFF3 to map Geneid to locus_tag and GFF gene symbol
extract_attr <- function(attr_vec, key) {
  pattern <- paste0("(^|.*;)", key, "=([^;]+).*$")
  has_key <- grepl(pattern, attr_vec)
  out <- rep(NA_character_, length(attr_vec))
  out[has_key] <- sub(pattern, "\\2", attr_vec[has_key])
  out
}

gff_lines <- readLines(gff_file, warn = FALSE)
gff_lines <- gff_lines[!grepl("^#", gff_lines) & nzchar(gff_lines)]
gff_parts <- strsplit(gff_lines, "\t", fixed = TRUE)
gff_parts <- gff_parts[sapply(gff_parts, length) >= 9]

gff_type <- sapply(gff_parts, `[`, 3)
gff_attr <- sapply(gff_parts, `[`, 9)
is_gene <- gff_type == "gene"

gff_map <- data.frame(
  Geneid = extract_attr(gff_attr[is_gene], "ID"),
  locus_tag = extract_attr(gff_attr[is_gene], "locus_tag"),
  gff_gene = extract_attr(gff_attr[is_gene], "gene"),
  gff_name = extract_attr(gff_attr[is_gene], "Name"),
  stringsAsFactors = FALSE
)
no_lt <- is.na(gff_map$locus_tag)
gff_map$locus_tag[no_lt] <- sub("^gene-", "", gff_map$Geneid[no_lt])
gff_map <- gff_map[!duplicated(gff_map$Geneid), ]

res_df <- merge(res_df, gff_map, by = "Geneid", all.x = TRUE, sort = FALSE)
still_na <- is.na(res_df$locus_tag)
res_df$locus_tag[still_na] <- sub("^gene-", "", res_df$Geneid[still_na])

# Parse KEGG BRITE for Translation pathways + protein families & AA-tRNA synthetases
keg_lines <- readLines(kegg_file, warn = FALSE)

in_translation_b <- FALSE
in_translation_c <- FALSE
in_aatRNA <- FALSE
trans_loci <- character(0)
aatRNA_loci <- character(0)
kegg_locus <- character(0)
kegg_symbol <- character(0)

for (ln in keg_lines) {
  ln <- gsub("<[^>]+>", "", ln)
  if (grepl("^A", ln)) {
    in_translation_b <- FALSE
    in_translation_c <- FALSE
    in_aatRNA <- FALSE
  } else if (grepl("^B\\s+", ln, perl = TRUE)) {
    in_translation_b <- grepl("^B\\s+09122\\b", ln, perl = TRUE)
    in_translation_c <- FALSE
    in_aatRNA <- FALSE
  } else if (grepl("^C\\s+", ln, perl = TRUE)) {
    in_translation_c <- in_translation_b ||
      grepl("^C\\s+(03010|00970|03011|03009|03016|03012)\\b", ln, perl = TRUE)
    in_aatRNA <- grepl("^C\\s+00970\\b", ln, perl = TRUE)
  } else if (grepl("^D\\s+", ln, perl = TRUE)) {
    rest <- sub("^D\\s+", "", ln, perl = TRUE)
    lt   <- sub("[;\\s].*$", "", rest, perl = TRUE)

    before_tab <- sub("\t.*$", "", rest)
    sym <- NA_character_
    if (grepl("^\\S+\\s+[A-Za-z0-9_.-]+(,\\s*[A-Za-z0-9_.-]+)*;", before_tab, perl = TRUE)) {
      sym <- sub("^\\S+\\s+([A-Za-z0-9_.-]+(,\\s*[A-Za-z0-9_.-]+)*);.*$", "\\1", before_tab, perl = TRUE)
    } else if (grepl("\tK[0-9]+\\s+[A-Za-z0-9_.-]+(,\\s*[A-Za-z0-9_.-]+)*;", rest, perl = TRUE)) {
      sym <- sub("^.*\tK[0-9]+\\s+([A-Za-z0-9_.-]+(,\\s*[A-Za-z0-9_.-]+)*);.*$", "\\1", rest, perl = TRUE)
    }
    if (!is.na(sym)) sym <- trimws(strsplit(sym, ",", fixed = TRUE)[[1]][1])

    kegg_locus <- c(kegg_locus, lt)
    kegg_symbol <- c(kegg_symbol, sym)

    if (in_translation_c) {
      trans_loci <- c(trans_loci, lt)
    }
    if (in_aatRNA && grepl("tRNA synthetase|tRNA ligase", rest, ignore.case = TRUE)) {
      aatRNA_loci <- c(aatRNA_loci, lt)
    }
  }
}

trans_loci <- unique(trans_loci)
aatRNA_loci <- unique(aatRNA_loci)

kegg_sym_df <- data.frame(locus_tag = kegg_locus, kegg_symbol = kegg_symbol,
                          stringsAsFactors = FALSE)
kegg_sym_df <- kegg_sym_df[!is.na(kegg_sym_df$kegg_symbol) &
                           !duplicated(kegg_sym_df$locus_tag), ]

res_df <- merge(res_df, kegg_sym_df, by = "locus_tag", all.x = TRUE, sort = FALSE)

res_df$gene_symbol <- ifelse(!is.na(res_df$gff_gene) & nzchar(res_df$gff_gene),
                             res_df$gff_gene, res_df$kegg_symbol)

# Apply curated UniProt gene symbols using ordered locus names
if (file.exists(uniprot_file)) {
  up <- read.delim(
    uniprot_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = ""
  )

  oln_col  <- grep("ordered locus", colnames(up), ignore.case = TRUE)[1]
  prim_col <- grep("primary", colnames(up), ignore.case = TRUE)[1]

  if (!is.na(oln_col) && !is.na(prim_col)) {
    oln_list <- strsplit(trimws(up[[oln_col]]), "\\s+")
    up_loci  <- unlist(oln_list)
    up_syms  <- rep(trimws(up[[prim_col]]), sapply(oln_list, length))

    valid <- !is.na(up_loci) & !is.na(up_syms) &
             nzchar(up_loci) & nzchar(up_syms) &
             !grepl("^SAOUHSC_", up_syms)
    up_loci <- up_loci[valid]
    up_syms <- up_syms[valid]

    keep   <- !duplicated(up_loci)
    up_map <- setNames(up_syms[keep], up_loci[keep])

    up_hit <- up_map[res_df$locus_tag]
    use_up <- !is.na(up_hit) & nzchar(up_hit)
    res_df$gene_symbol[use_up] <- up_hit[use_up]
    cat("UniProt gene symbols applied:", sum(use_up), "\n")
  } else {
    warning("Could not find 'ordered locus' and 'primary' columns in UniProt TSV.")
  }
}

res_df$is_translation <- res_df$locus_tag %in% trans_loci
res_df$is_aa_tRNA_syn <- res_df$locus_tag %in% aatRNA_loci

res_df <- res_df[order(res_df$padj, na.last = TRUE), ]

cat("Translation genes matched:", sum(res_df$is_translation),
    "| AA-tRNA synthetases:", sum(res_df$is_aa_tRNA_syn), "\n")
cat("Fig. 3c highlighted genes found:",
    paste(intersect(c("frr", "infA", "infB", "infC", "tsf", "pth"),
                    res_df$gene_symbol[res_df$is_translation]), collapse = ", "), "\n")

write.csv(res_df, file = out_csv, row.names = FALSE)



### Plot Fig. 3c: MA-plot of translation-related genes
plot_tr <- res_df[res_df$is_translation &
                  !is.na(res_df$baseMean) & res_df$baseMean > 0 &
                  !is.na(res_df$log2FoldChange), ]
plot_tr$log2BaseMean <- log2(plot_tr$baseMean)
plot_tr$sig_status   <- factor(
  ifelse(plot_tr$significant, "Significant", "Non-significant"),
  levels = c("Significant", "Non-significant")
)
plot_tr <- plot_tr[order(plot_tr$significant), ]

syn_df <- plot_tr[plot_tr$is_aa_tRNA_syn, ]

# Build leader-line coordinates for highlighted translation factors
label_offsets <- list(
  frr = c(-2.2,  2.2),
  infA = c(-1.5,  2.6),
  tsf = c( 2.2,  0.8),
  infC = c( 2.6, -0.5),
  infB = c( 2.6, -0.7),
  pth = c(-4.8, -0.5)
)

label_rows <- lapply(names(label_offsets), function(g) {
  hit <- which(tolower(plot_tr$gene_symbol) == tolower(g))
  if (length(hit) >= 1) {
    dx <- label_offsets[[g]][1]
    dy <- label_offsets[[g]][2]
    data.frame(
      label = g,
      x = plot_tr$log2BaseMean[hit[1]],
      y = plot_tr$log2FoldChange[hit[1]],
      xend = plot_tr$log2BaseMean[hit[1]] + dx,
      yend = plot_tr$log2FoldChange[hit[1]] + dy,
      xlab = plot_tr$log2BaseMean[hit[1]] + dx + ifelse(dx >= 0, 0.25, -0.25),
      hjust = ifelse(dx >= 0, 0, 1),
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }
})
label_df <- do.call(rbind, label_rows)

p_fig3c <- ggplot(plot_tr, aes(x = log2BaseMean, y = log2FoldChange)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", size = 0.9) +
  geom_point(aes(colour = sig_status), size = 2.0) +
  geom_point(data = syn_df, aes(x = log2BaseMean, y = log2FoldChange),
             shape = 1, size = 2.3, stroke = 1.1, colour = "black",
             inherit.aes = FALSE) +
  scale_colour_manual(
    name   = NULL,
    values = c("Significant" = "red", "Non-significant" = "grey")
  ) +
  scale_x_continuous(breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(breaks = seq(-6, 5, by = 1)) +
  coord_cartesian(xlim = c(0, 20), ylim = c(-6, 5), expand = FALSE) +
  annotate("point", x = 9.8, y = -5.4, shape = 1, size = 2.3, stroke = 1.1, colour = "black") +
  annotate("text",  x = 10.4, y = -5.4, label = "AA-tRNA synthetases",
           fontface = "italic", hjust = 0, size = 3.8) +
  labs(
    x = expression(Log[2] ~ "base Mean"),
    y = expression(Log[2] ~ "Fold Change")
  ) +
  theme_classic(base_size = 13) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, size = 1.1),
    axis.line = element_blank(),
    axis.text = element_text(colour = "black"),
    legend.position = c(0.19, 0.11),
    legend.background = element_rect(fill = "transparent", colour = NA),
    legend.key = element_rect(fill = "transparent", colour = NA)
  )

if (!is.null(label_df) && nrow(label_df) > 0) {
  p_fig3c <- p_fig3c +
    geom_segment(data = label_df,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 colour = "black", size = 0.8, inherit.aes = FALSE) +
    geom_text(data = label_df,
              aes(x = xlab, y = yend, label = label, hjust = hjust),
              fontface = "italic", size = 4.0, colour = "black",
              inherit.aes = FALSE)
}

pdf(out_fig3c, width = 6.5, height = 6.5)
print(p_fig3c)
dev.off()



### Plot Supplementary Fig. 3: MA-plot of complete RNA-seq dataset
plot_all <- res_df[!is.na(res_df$baseMean) & res_df$baseMean > 0 &
                   !is.na(res_df$log2FoldChange), ]

ylim_supp <- 4.0
plot_all$y_plot <- ifelse(plot_all$log2FoldChange >  ylim_supp,  ylim_supp + 0.12,
                   ifelse(plot_all$log2FoldChange < -ylim_supp, -ylim_supp - 0.12,
                          plot_all$log2FoldChange))
plot_all$clip_status <- ifelse(plot_all$log2FoldChange >  ylim_supp, "up",
                        ifelse(plot_all$log2FoldChange < -ylim_supp, "down", "normal"))
plot_all$sig_status <- ifelse(plot_all$significant, "Significant", "Non-significant")

# Draw non-significant points first, significant on top
plot_all <- plot_all[order(plot_all$significant), ]

p_supp3 <- ggplot(plot_all, aes(x = baseMean, y = y_plot)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", size = 0.5) +
  geom_point(aes(colour = sig_status, fill = sig_status, shape = clip_status),
             size = 1.6, alpha = 0.6) +
  scale_x_log10(
    breaks = c(1, 100, 10000),
    labels = c(expression(10^0), expression(10^2), expression(10^4))
  ) +
  scale_y_continuous(breaks = seq(-4, 4, by = 2)) +
  coord_cartesian(ylim = c(-4.2, 4.2)) +
  scale_colour_manual(
    values = c("Non-significant" = "black", "Significant" = "red"),
    guide = "none"
  ) +
  scale_fill_manual(
    values = c("Non-significant" = "black", "Significant" = "red"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("normal" = 16, "up" = 24, "down" = 25),
    guide = "none"
  ) +
  labs(
    x = "Mean of normalized counts",
    y = expression(log[2] ~ "fold change")
  ) +
  theme_gray(base_size = 12)

pdf(out_supp3, width = 7.5, height = 6)
print(p_supp3)
dev.off()



### Plot Supplementary Fig. 3 (with LFC shrinkage, matching Sequana/published style)
plot_shrunk <- res_df[!is.na(res_df$baseMean) & res_df$baseMean > 0 &
                      !is.na(res_df$log2FoldChange_shrunk), ]

plot_shrunk$y_plot <- ifelse(plot_shrunk$log2FoldChange_shrunk >  ylim_supp,  ylim_supp + 0.12,
                      ifelse(plot_shrunk$log2FoldChange_shrunk < -ylim_supp, -ylim_supp - 0.12,
                             plot_shrunk$log2FoldChange_shrunk))
plot_shrunk$clip_status <- ifelse(plot_shrunk$log2FoldChange_shrunk >  ylim_supp, "up",
                           ifelse(plot_shrunk$log2FoldChange_shrunk < -ylim_supp, "down", "normal"))
plot_shrunk$sig_status <- ifelse(plot_shrunk$significant, "Significant", "Non-significant")
plot_shrunk <- plot_shrunk[order(plot_shrunk$significant), ]

p_supp3_shrunk <- ggplot(plot_shrunk, aes(x = baseMean, y = y_plot)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", size = 0.5) +
  geom_point(aes(colour = sig_status, fill = sig_status, shape = clip_status),
             size = 1.6, alpha = 0.6) +
  scale_x_log10(
    breaks = c(1, 100, 10000),
    labels = c(expression(10^0), expression(10^2), expression(10^4))
  ) +
  scale_y_continuous(breaks = seq(-4, 4, by = 2)) +
  coord_cartesian(ylim = c(-4.2, 4.2)) +
  scale_colour_manual(
    values = c("Non-significant" = "black", "Significant" = "red"),
    guide = "none"
  ) +
  scale_fill_manual(
    values = c("Non-significant" = "black", "Significant" = "red"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("normal" = 16, "up" = 24, "down" = 25),
    guide = "none"
  ) +
  labs(
    x = "Mean of normalized counts",
    y = expression(log[2] ~ "fold change")
  ) +
  theme_gray(base_size = 12)

pdf(out_supp3_shrunk, width = 7.5, height = 6)
print(p_supp3_shrunk)
dev.off()