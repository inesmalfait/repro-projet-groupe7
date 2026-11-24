# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-seq
# Differential expression analysis using DESeq2
#
# Two independent transcript-level comparisons:
#   - Day 11: infected vs control
#   - Day 33: infected vs control
#
# Salmon quantifications are imported with tximport (txOut=TRUE).
# Estimated transcript counts are rounded to integers and used to construct
# a DESeqDataSet with DESeqDataSetFromMatrix.
#
# This is a transcript-level adaptation, not the standard gene-level
# tximport-to-DESeq2 workflow.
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

if (anyDuplicated(samples$sample) || anyDuplicated(samples$run)) {
    stop("Sample names and SRA run IDs must be unique.")
}

if (!all(samples$condition %in% c("control", "infected"))) {
    stop("Unexpected condition labels.")
}

samples$condition <- factor(
    samples$condition,
    levels = c("control", "infected")
)

# -------------------------------------------------------------------------
# Salmon quantification files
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

# -------------------------------------------------------------------------
# Differential expression for each timepoint
# -------------------------------------------------------------------------

for (tp in c("11", "33")) {

    message("Processing timepoint: ", tp)

    selected <- samples[samples$timepoint == tp, , drop = FALSE]

    if (nrow(selected) != 6) {
        stop("Expected 6 samples at timepoint ", tp)
    }

    if (sum(selected$condition == "control") != 3 ||
        sum(selected$condition == "infected") != 3) {
        stop("Expected 3 control and 3 infected samples at day ", tp)
    }

    selected_files <- files[selected$sample]

    # Import transcript-level estimated counts from Salmon
    txi_subset <- tximport(
        selected_files,
        type = "salmon",
        txOut = TRUE
    )

    # Explicitly align metadata to quantification matrix columns
    coldata <- selected
    rownames(coldata) <- coldata$sample

    if (!all(colnames(txi_subset$counts) %in% rownames(coldata))) {
        stop("Sample names in tximport do not match sample metadata.")
    }

    coldata <- coldata[colnames(txi_subset$counts), , drop = FALSE]

    if (!identical(colnames(txi_subset$counts), rownames(coldata))) {
        stop("Sample order mismatch between counts and metadata.")
    }

    # Use estimated transcript counts, rounded to integer values
    count_matrix <- round(txi_subset$counts)

    # Remove transcripts with very low total counts
    keep <- rowSums(count_matrix) >= 10
    count_matrix <- count_matrix[keep, , drop = FALSE]

    if (nrow(count_matrix) == 0) {
        stop("No transcripts retained after count filtering.")
    }

    # Construct DESeq2 object at transcript level
    dds <- DESeqDataSetFromMatrix(
        countData = count_matrix,
        colData = coldata,
        design = ~ condition
    )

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
        ,
        drop = FALSE
    ]

    write.csv(
        det,
        file = file.path(
            output_dir,
            paste0("DESeq2_day", tp, "_DET.csv")
        ),
        row.names = FALSE
    )

    # Save the DESeq2 object
    saveRDS(
        dds,
        file = file.path(
            output_dir,
            paste0("DESeq2_day", tp, ".rds")
        )
    )

    message(
        "Timepoint ", tp,
        ": ", nrow(det), " DET selected."
    )
}

message("Differential expression analyses completed.")
