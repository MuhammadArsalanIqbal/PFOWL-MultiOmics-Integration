# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 05 | Molecular weights and feature identities
#
# Retrieve signed MOFA weights, reconcile view-specific feature identities and
# join feature-level statistics. Weight magnitude indicates contribution to a
# latent factor, not significance or the direction of a strain contrast.
# ==============================================================================

message("Top MOFA weights joined to discovery stats...")
# MOFA2 get_weights() commonly returns features x factors, but verify by names.
# Never assume that a weight's row name is identical to the input feature ID.
weights <- MOFA2::get_weights(best_model)
all_weights_list <- list()
weight_qc <- list()

for (v in names(data_list)) {
  if (!v %in% names(weights)) stop("Missing MOFA weight view: ", v)
  w <- as.matrix(weights[[v]])
  feature_ids <- rownames(data_list[[v]])
  # Detect which dimension contains the MOFA factors.
  row_hits <- sum(rownames(w) %in% factor_names)
  col_hits <- sum(colnames(w) %in% factor_names)
  if (row_hits > col_hits) w <- t(w)
  if (is.null(rownames(w)) || is.null(colnames(w)))
    stop("Weight matrix has missing dimension names for view: ", v)
  if (!all(factor_names %in% colnames(w)))
    stop("MOFA factors not found in weight columns for view: ", v)
  # Use exact matching first; strip a trailing _View only if unambiguous.
  original_names <- rownames(w)
  idx <- match(original_names, feature_ids)
  missing <- which(is.na(idx))
  if (length(missing)) {
    suffix <- paste0("_", v)
    cleaned <- ifelse(endsWith(original_names[missing], suffix),
                      substr(original_names[missing], 1,
                             nchar(original_names[missing]) - nchar(suffix)),
                      original_names[missing])
    candidate <- match(cleaned, feature_ids)
    idx[missing] <- candidate
  }
  weight_qc[[v]] <- data.frame(View=v, MOFA_Feature=original_names,
                               Matched_Feature=ifelse(is.na(idx), NA_character_, feature_ids[pmax(1L, ifelse(is.na(idx),1L,idx))]),
                               Matched=!is.na(idx))
  for (f in factor_names) {
    all_weights_list[[paste(v,f)]] <- data.frame(
      View=v, Factor=f, MOFA_Feature=original_names,
      Feature=ifelse(is.na(idx), NA_character_, feature_ids[pmax(1L, ifelse(is.na(idx),1L,idx))]),
      Weight=as.numeric(w[,f]), Abs_Weight=abs(as.numeric(w[,f])))
  }
}
weight_qc_df <- dplyr::bind_rows(weight_qc)
intermediate_csv(weight_qc_df, file.path(table_dir,"QC_MOFA_Weight_Feature_Matching.csv"), row.names=FALSE)
if (any(!weight_qc_df$Matched)) {
  warning(sum(!weight_qc_df$Matched), " MOFA weight IDs did not match input features; excluded from feature plots. See QC table.")
}
all_weights_final <- dplyr::bind_rows(all_weights_list)
intermediate_csv(all_weights_final, file.path(table_dir,"Supplementary_Table_ALL_Weights.csv"), row.names=FALSE)
valid_weights <- all_weights_final %>% filter(!is.na(Feature))
top10_final <- valid_weights %>% group_by(View,Factor) %>%
  slice_max(Abs_Weight,n=10,with_ties=FALSE) %>% ungroup()
top10_interpreted <- top10_final %>% left_join(discovery_df,by=c("View","Feature"))
intermediate_csv(top10_interpreted,file.path(table_dir,"Supplementary_Table_Top10_Weights_With_Stats.csv"),row.names=FALSE)


