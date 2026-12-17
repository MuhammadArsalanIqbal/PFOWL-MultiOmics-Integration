# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 01 | Metadata and five molecular data views
#
# Validate the 2 × 7 cross-sectional design and load the five already-
# transformed data matrices. Samples are aligned by animal ID; missing values
# are retained and no second scaling is applied.
# ==============================================================================

message("Validating metadata...")
metadata <- read.csv(file.path(input_dir, "Metadata.csv"), check.names = FALSE, stringsAsFactors = FALSE)
metadata$SampleID <- trimws(as.character(metadata$SampleID))
if (any(is.na(metadata$SampleID)) || any(metadata$SampleID == "")) stop("Blank SampleIDs.")
if (anyDuplicated(metadata$SampleID)) stop("Duplicate SampleIDs.")

metadata$Strain <- factor(trimws(as.character(metadata$Strain)), levels = c("LB", "LSL"))
metadata$Timepoint <- suppressWarnings(as.numeric(as.character(metadata$Timepoint)))
stopifnot(!anyNA(metadata$Strain), all(is.finite(metadata$Timepoint)))
if (anyNA(metadata$Strain) || any(!metadata$Timepoint %in% c(16,17,18,20,21,22,23))) stop("Invalid strain or sampling week")
# Continuous week is centered for slope/interaction tests; categorical week
# accommodates nonlinear developmental profiles. Sampling is cross-sectional.
metadata$Timepoint_c <- metadata$Timepoint - mean(metadata$Timepoint, na.rm = TRUE)
metadata$Timepoint_factor <- factor(metadata$Timepoint, levels = sort(unique(metadata$Timepoint)))

# ------------------------------------------------------------------------------
# 2. DATA LOADING
# ------------------------------------------------------------------------------
data_files <- c(
  Femur_mRNA = "Femur_mRNA.csv",
  Microbiome = "Microbiome.csv", jejunum_mRNA = "jejunum_mRNA.csv",
  miRNA = "miRNA.csv", Blood_Biomarkers = "Blood_Biomarkers.csv"
)
if (!all(file.exists(file.path(input_dir, data_files)))) stop("Missing data files.")

# Align each feature-by-animal matrix to the metadata order. Missing and
# non-finite observations become NA; MOFA handles these without imputation.
# Retain features with at least two finite measurements and nonzero variance.
load_align_clean <- function(file, master_samples, min_observed = 2L, full_path = FALSE) {
  df <- read.csv(if (full_path) file else file.path(input_dir, file), check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN"))
  feature_ids <- trimws(as.character(df[[1]]))
  if(anyNA(feature_ids) || any(!nzchar(feature_ids)) || anyDuplicated(feature_ids)) stop("Invalid or duplicate feature IDs: ",file)
  data_ids <- trimws(names(df)[-1])
  if(anyDuplicated(data_ids) || any(!data_ids %in% master_samples)) stop("Duplicate or unknown sample IDs: ",file)

  stopifnot(!anyDuplicated(data_ids), all(data_ids %in% master_samples))
  n_feat <- length(feature_ids); n_samp <- length(data_ids)
  mat <- matrix(NA_real_, nrow = n_feat, ncol = n_samp, dimnames = list(feature_ids, data_ids))
  for (j in seq_len(n_samp)) mat[, j] <- suppressWarnings(as.numeric(as.character(df[[j + 1]])))

  aligned <- matrix(NA_real_, nrow = n_feat, ncol = length(master_samples), dimnames = list(feature_ids, master_samples))
  matched <- intersect(master_samples, data_ids)
  aligned[, matched] <- mat[, matched, drop = FALSE]
  aligned[!is.finite(aligned)] <- NA_real_
  observed <- rowSums(is.finite(aligned))
  var_val <- apply(aligned, 1, function(z) { z <- z[is.finite(z)]; if (length(z) < 2L) return(NA_real_); stats::var(z) })
  keep <- observed >= min_observed & is.finite(var_val) & var_val > 0
  cleaned <- aligned[keep, , drop = FALSE]
  list(matrix = cleaned, qc = data.frame(view = tools::file_path_sans_ext(basename(file)), input = n_feat, retained = nrow(cleaned)))
}

message("Loading and aligning omics views...")
loaded <- lapply(data_files, load_align_clean, master_samples = metadata$SampleID)
data_list <- lapply(loaded, `[[`, "matrix")
stopifnot(length(data_list)==5L, all(table(metadata$Strain, metadata$Timepoint_factor)==10L), nrow(metadata)==140L)
intermediate_csv(do.call(rbind, lapply(loaded, `[[`, "qc")), file.path(table_dir, "view_QC.csv"), row.names = FALSE)



# Optional strict validation with a privately supplied input checksum manifest.
# Structural input validation below is always performed.
manifest_path <- Sys.getenv("MOFA_INPUT_MANIFEST", unset = file.path(repo_root,"reference","Input_checksums.csv"))
if (file.exists(manifest_path)) {
  expected_inputs <- read.csv(manifest_path, stringsAsFactors=FALSE)
  stopifnot(all(c("File","MD5") %in% names(expected_inputs)),
            !anyDuplicated(expected_inputs$File),
            setequal(expected_inputs$File, required_files))
  actual_md5 <- unname(tools::md5sum(file.path(input_dir,expected_inputs$File)))
  if (!identical(actual_md5,expected_inputs$MD5))
    stop("Input checksums differ from the privately supplied manifest.")
} else {
  message("No private checksum manifest supplied; exact input identity not verified.")
}

# Explicit check for technical controls and expected dimensions.
removed_controls <- c("Quail_18S", "cel-miR-39-3p")
stopifnot(nrow(data_list$miRNA)==90L, ncol(data_list$miRNA)==140L,
          !any(removed_controls %in% rownames(data_list$miRNA)),
          sum(vapply(data_list,nrow,integer(1)))==2553L)
message("Validated 90 miRNA targets and 2553 total molecular features.")
