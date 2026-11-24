
# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-seq
# Differential expression analysis using DESeq2
#
# Two independent comparisons:
#   - Day 11: infected vs control
#   - Day 33: infected vs control
#
# Transcript-level analysis using Salmon quantifications and tximport.
# =============================================================================

suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
})

# -------------------------------------------------------------------------
# Arguments
# -------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
    stop(
        "Usage: Rscript deseq2.R samples.tsv quantification_dir output_dir"
    )
}

sample_file <- args[1]
quant_dir   <- args[2]
output_dir  <- args[3]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Sample metadata
# -------------------------------------------------------------------------

samples <- read.delim(
    sample_file,
    header = TRUE,
    stringsAsFactors = FALSE
)

required_columns <- c("sample", "run", "condition", "timepoint")

if (!all(required_columns %in% colnames(samples))) {
    stop("Missing required columns in sample metadata.")
}

samples$condition <- factor(
    samples$condition,
    levels = c("control", "infected")
)

# -------------------------------------------------------------------------
# Import Salmon quantifications
# -------------------------------------------------------------------------

files <- file.path(
    quant_dir,
    samples$run,
    "quant.sf"
)

names(files) <- samples$sample

if (!all(file.exists(files))) {
    stop("Some Salmon quantification files are missing.")
}

txi <- tximport(
    files,
    type = "salmon",
    txOut = TRUE
)

# -------------------------------------------------------------------------
# Differential expression for each timepoint
# -------------------------------------------------------------------------

for (tp in c("11", "33")) {

    message("Processing timepoint: ", tp)

    selected <- samples[samples$timepoint == tp, ]

    if (nrow(selected) != 6) {
        stop("Expected 6 samples at timepoint ", tp)
    }

    selected_files <- files[selected$sample]

    txi_subset <- tximport(
        selected_files,
        type = "salmon",
        txOut = TRUE
    )

    coldata <- selected
    rownames(coldata) <- coldata$sample

    # Ensure metadata and count matrix are aligned
    coldata <- coldata[colnames(txi_subset$counts), , drop = FALSE]

    dds <- DESeqDataSetFromTximport(
        txi_subset,
        colData = coldata,
        design = ~ condition
    )

    # Remove transcripts with very low counts
    dds <- dds[rowSums(counts(dds)) >= 10, ]

    # Differential expression analysis
    dds <- DESeq(dds)

    res <- results(
        dds,
        contrast = c("condition", "infected", "control")
    )

    res_df <- as.data.frame(res)
    res_df$transcript_id <- rownames(res_df)

    # Export full results
    write.csv(
        res_df,
        file = file.path(
            output_dir,
            paste0("DESeq2_day", tp, "_all.csv")
        ),
        row.names = FALSE
    )

    # DET selection according to project thresholds
    det <- res_df[
        !is.na(res_df$pvalue) &
        res_df$pvalue < 0.05 &
        abs(res_df$log2FoldChange) >= 1.5,
    ]

    write.csv(
        det,
        file = file.path(
            output_dir,
            paste0("DESeq2_day", tp, "_DET.csv")
        ),
        row.names = FALSE
    )

    message(
        "Timepoint ", tp,
        ": ", nrow(det), " DET selected."
    )

    # Save the DESeq2 object for further analyses
    saveRDS(
        dds,
        file = file.path(
            output_dir,
            paste0("DESeq2_day", tp, ".rds")
        )
    )
}

message("Differential expression analyses completed.")
