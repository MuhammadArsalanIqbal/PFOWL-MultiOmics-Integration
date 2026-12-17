# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 00 | Configuration, dependencies and output helpers
#
# Prepare a portable project directory, check input files, load packages and
# define shared export and significance-label functions. No analysis is run
# until the input files are available.
# ==============================================================================

# Run the analysis in a clean R session. Inputs have already undergone
# the view-specific preprocessing and feature-wise Z-score standardization
# described in the manuscript. This pipeline does not repeat those steps.

# Required packages: the original analytical and plotting dependencies.
required_packages <- c(
  "MOFA2", "ggplot2", "dplyr", "tidyr", "ggrepel", "patchwork",
  "stringr", "lpSolve", "broom", "pheatmap", "openxlsx", "scales", "tibble", "ggtext"
)
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Install the required R packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(MOFA2); library(ggplot2); library(dplyr); library(tidyr); library(ggrepel)
  library(patchwork); library(stringr); library(lpSolve); library(broom); library(pheatmap)
})


# Seed for plotting; each MOFA model has its own training seed (1–5).
set.seed(1L)

# Paths are relative to the repository root unless overridden by environment
# variables. No workstation-specific or institutional filesystem is required.
input_dir <- Sys.getenv("MOFA_INPUT_DIR", unset = file.path(getwd(), "data"))
main_dir <- Sys.getenv("MOFA_OUTPUT_DIR", unset = file.path(getwd(), "five_views_mofa_result_90miRNA"))
if (!dir.exists(input_dir) && file.exists(file.path(getwd(), "Metadata.csv"))) input_dir <- getwd()
if (!dir.exists(input_dir)) stop("Input directory not found: ", input_dir)
input_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)
required_files <- c(
  "Metadata.csv", "Femur_mRNA.csv", "Microbiome.csv",
  "jejunum_mRNA.csv", "miRNA.csv", "Blood_Biomarkers.csv",
  "Growth_Bone_Phenotypes.csv"
)
missing_files <- required_files[!file.exists(file.path(input_dir, required_files))]
if (length(missing_files)) {
  stop("Missing input files in ", input_dir, ": ", paste(missing_files, collapse = ", "))
}
if (file.exists(main_dir) || dir.exists(main_dir)) {
  stop("Output path already exists; choose a fresh MOFA_OUTPUT_DIR: ", main_dir)
}

# Keep the six output groups, including the complete analysis audit. Retaining
# intermediate statistics helps reproduce the reported numbers and inspect QC.
main_fig <- file.path(main_dir, "01_Main_Figures")
main_tab <- file.path(main_dir, "06_Analysis_Audit", "Supporting_Tables")
supp_fig <- file.path(main_dir, "06_Analysis_Audit", "Supporting_Figures")
journal_tab <- file.path(main_dir, "04_Supplementary_Tables")
model_dir <- file.path(main_dir, "05_Main_Model")
work_dir <- file.path(main_dir, "06_Analysis_Audit")
table_dir <- file.path(work_dir, "Statistics")
supp_dir <- file.path(work_dir, "Audit")
plot_dir <- main_fig
for (d in c(main_fig, file.path(main_dir,"02_Main_Tables"), main_tab, supp_fig, journal_tab, model_dir, table_dir, supp_dir)) {
  if (!dir.create(d, recursive = TRUE, showWarnings = FALSE) && !dir.exists(d)) {
    stop("Cannot create output directory: ", d)
  }
}

# Common colors across all figure modules (unchanged from the source script).
strain_colors <- c(LB = "#E41A1C", LSL = "#1B7837")
view_colors <- c(
  Femur_mRNA = "#CDAB90", Microbiome = "#ED8F3A",
  jejunum_mRNA = "#967997", miRNA = "#356A8A", Blood_Biomarkers = "#7D2E2C"
)

# Output helpers: retain intermediate CSV files for reproducibility and audit.
intermediate_csv <- function(...) utils::write.csv(...)
supplement_csv <- function(data, filename) {
  target <- file.path(supp_dir, filename)
  utils::write.csv(data, target, row.names = FALSE, na = "")
  message("Supplementary table: ", basename(target), " (", nrow(data), " rows)")
  invisible(target)
}


# Single-sheet manuscript workbooks.
# Collect computed tables; final export adds the original journal formatting.
manuscript_tables <- new.env(parent=emptyenv())
workbook <- function(filename,d) {
  assign(filename,as.data.frame(d),envir=manuscript_tables)
  invisible(d)
}
# Plot-only significance symbols from BH-adjusted FDR; original numeric FDR
# values remain in exported CSV tables. NA is never called nonsignificant.
fdr_stars <- function(q) {
  ifelse(!is.finite(q), "NA",
         ifelse(q < 0.001, "***",
                ifelse(q < 0.01, "**",
                       ifelse(q < 0.05, "*", "ns"))))
}
STAR_LEGEND <- "BH-FDR: *** < 0.001; ** < 0.01; * < 0.05; ns >= 0.05; NA = not estimable"

# Numeric BH-FDR presentation: R stores the original full-precision q in tables.
# Display small q in scientific notation to avoid misleading 0.0000 labels.
format_original_fdr <- function(q) {
  vapply(as.numeric(q), function(z) {
    if (!is.finite(z)) return("NA")
    if (z == 0) return("< 1e-300") # numerical underflow, not literal q=0
    if (z < 0.001) return(formatC(z, format="e", digits=1))
    formatC(z, format="f", digits=4)
  }, character(1))
}

# Record the package versions of this execution, not assumed versions.
writeLines(capture.output(sessionInfo()), file.path(table_dir, "SessionInfo_start.txt"))


