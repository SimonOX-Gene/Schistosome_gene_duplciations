#!/usr/bin/env Rscript

# ==============================================================================
# Script Name: CalculatePairwiseW_fromtree.R
# Description: Automatically parses a PAML codeml output file (model = 0 or 2)
#              to extract dN and dS trees, builds a branch-wise dN/dS tree, 
#              and calculates a comprehensive pairwise cophenetic tip-to-tip table.
# Author:      Andrés Iriarte / Laboratorio de Biología Computacional
# Version:     1.2.0
# Usage:       ./CalculatePairwiseW_fromtree.R <codeml_output_file> [output_prefix] [threshold]
# ==============================================================================

# Clean workspace and suppress package startup alerts
rm(list = ls())
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(ape))

# ------------------------------------------------------------------------------
# 1. Command Line Argument Handling
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  cat("\nCRITICAL ERROR: Missing input file path.\n")
  cat("Usage:   ./CalculatePairwiseW_fromtree.R <codeml_output_file> [output_prefix] [threshold]\n")
  cat("Example: ./CalculatePairwiseW_fromtree.R pairwise.out my_paralogs_run 0.05\n\n")
  quit(status = 1)
}

# Assign positional arguments dynamically with robust fallbacks
paml_output_file <- args[1]
output_prefix    <- ifelse(!is.na(args[2]) && args[2] != "", args[2], "codeml_parsed")

# Capture threshold from 3rd argument, if missing fallback to standard 0.01
threshold_input  <- args[3]
threshold        <- ifelse(!is.na(threshold_input), as.numeric(threshold_input), 0.01)

# Guard clause to verify threshold is a valid number
if (is.na(threshold)) {
  stop("CRITICAL ERROR: The threshold argument provided is not a valid number (e.g., 0.01, 0.05).")
}

# Guard clause to verify file existence
if (!file.exists(paml_output_file)) {
  stop(paste0("CRITICAL ERROR: The input file '", paml_output_file, "' does not exist in this directory."))
}

# Define dynamic output destinations
nwk_output_file  <- paste0(output_prefix, "_dnds_tree.nwk")
csv_output_file  <- paste0(output_prefix, "_cophenetic_matrix.csv")
list_output_file <- paste0(output_prefix, "_pairwise_list.tsv")

# Print parameter log to console for pipeline traceability
cat("\n======================================================\n")
cat("LBC PAML PARSER CONFIGURATION:\n")
cat("-> Input File:", paml_output_file, "\n")
cat("-> Output Prefix:", output_prefix, "\n")
cat("-> Biological dS Threshold:", threshold, "\n")
cat("======================================================\n\n")

# ------------------------------------------------------------------------------
# 2. Read and Scan PAML File
cat(paste0("Scanning '", paml_output_file, "' for dS and dN trees...\n"))
file_lines <- readLines(paml_output_file, warn = FALSE)

ds_index <- grep("dS tree:", file_lines)
dn_index <- grep("dN tree:", file_lines)

if (length(ds_index) == 0 || length(dn_index) == 0) {
  stop("PARSING ERROR: Could not locate 'dS tree:' or 'dN tree:' tags. Ensure your codeml run finished completely.")
}

# Safely extract strings directly below the matched header line
ds_text <- trimws(file_lines[ds_index + 1])
dn_text <- trimws(file_lines[dn_index + 1])

# ------------------------------------------------------------------------------
# 3. Import Trees into Phylogeny Objects
tree_ds <- read.tree(text = ds_text)
tree_dn <- read.tree(text = dn_text)

# Clone topology for dN/dS calculations
tree_dnds  <- tree_dn
ds_lengths <- tree_ds$edge.length
dn_lengths <- tree_dn$edge.length

# Apply dynamic threshold branch-by-branch for the Newick tree output
calculated_omega <- ifelse(ds_lengths <= threshold, 0, dn_lengths / ds_lengths)
tree_dnds$edge.length <- calculated_omega

# Write Newick file out
write.tree(tree_dnds, file = nwk_output_file)
cat(paste0("Successfully exported dN/dS branch tree to: ", nwk_output_file, "\n"))

# ------------------------------------------------------------------------------
# 4. Compute Cumulative Matrices (Method B)
dist_dn_raw <- cophenetic(tree_dn)
dist_ds_raw <- cophenetic(tree_ds)

# Divide total non-synonymous distance by total synonymous distance
dist_matrix_pairwise_dnds <- dist_dn_raw / dist_ds_raw

# Filter total path combinations where cumulative dS is below your dynamic threshold
dist_matrix_pairwise_dnds[dist_ds_raw <= threshold] <- 0

# Clean up undefined results (NaN or Inf) arising from divisions by absolute 0
dist_matrix_pairwise_dnds[is.na(dist_matrix_pairwise_dnds) | is.infinite(dist_matrix_pairwise_dnds)] <- 0

# ------------------------------------------------------------------------------
# 5. Export Square Matrix File
write.csv(as.matrix(dist_matrix_pairwise_dnds), file = csv_output_file)
cat(paste0("Successfully exported cophenetic selection matrix to: ", csv_output_file, "\n"))

# ------------------------------------------------------------------------------
# 6. Convert to Comprehensive Pairwise List via Strict Grid Matrix Subsetting
cat("Building a multi-column pairwise list containing raw dN, dS, and dN/dS ratios...\n")

# Use lower.tri to extract only unique non-redundant pairs (removes symmetry and self-comparisons)
lower_indices <- which(lower.tri(dist_matrix_pairwise_dnds, diag = FALSE), arr.ind = TRUE)

# Safely map indices back to actual sequence labels (matrix row and column names)
tip_names_row <- rownames(dist_matrix_pairwise_dnds)[lower_indices[, 1]]
tip_names_col <- colnames(dist_matrix_pairwise_dnds)[lower_indices[, 2]]

# Compile the columns explicitly by querying values at matched matrix grids
pairwise_list <- data.frame(
  Tip1        = tip_names_row,
  Tip2        = tip_names_col,
  dN          = dist_dn_raw[lower_indices],
  dS          = dist_ds_raw[lower_indices],
  dN_dS_Ratio = dist_matrix_pairwise_dnds[lower_indices]
)

# Re-sort rows cleanly by Tip1 then Tip2
pairwise_list <- pairwise_list[order(pairwise_list$Tip1, pairwise_list$Tip2), ]

# Save as a tab-separated file (TSV)
write.table(pairwise_list, file = list_output_file, sep = "\t", 
            row.names = FALSE, quote = FALSE)

cat(paste0("Successfully exported comprehensive pairwise list to: ", list_output_file, "\n"))
cat("Pipeline execution completed successfully.\n")

