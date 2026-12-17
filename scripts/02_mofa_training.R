# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 02 | MOFA2 training and model selection
#
# Train five models with the original seed, convergence, iteration and scaling
# settings. Select the reference model by factor count, ELBO-tail relative
# variance and final ELBO. Archive every HDF5 model.
# ==============================================================================

message("Training MOFA2 models (5 seeds)...")
seeds_to_test <- 1:5
trained_models <- list(); diagnostics_list <- list()
# Input has changed: old 92-feature HDF5 models are incompatible.
reuse_dir <- ""
if(nzchar(Sys.getenv("MOFA_REUSE_MODEL_DIR", unset="")))
  message("Ignoring MOFA_REUSE_MODEL_DIR: fresh training is mandatory for 90 miRNAs.")

# Five independent initializations; ten initial factors and the original
# factor-dropping threshold of 0.01. The MOFA2 default likelihood is retained.
for (s in seeds_to_test) {
  outfile <- file.path(model_dir, paste0("MOFA_seed_", s, ".hdf5"))
    mofa_obj <- create_mofa(data_list)
    data_opts <- get_default_data_options(mofa_obj); data_opts$scale_views <- FALSE; data_opts$scale_groups <- FALSE
    model_opts <- get_default_model_options(mofa_obj); model_opts$num_factors <- 10
    train_opts <- get_default_training_options(mofa_obj)
    train_opts$seed <- s; train_opts$convergence_mode <- "medium"
    train_opts$drop_factor_threshold <- 0.01; train_opts$maxiter <- 1000
  
    mofa_obj <- prepare_mofa(mofa_obj, data_options = data_opts, model_options = model_opts, training_options = train_opts)
    model <- run_mofa(mofa_obj, outfile = outfile, use_basilisk = TRUE)
  trained_models[[as.character(s)]] <- model

  # Exclude missing and infinite ELBO records from convergence calculations.
  elbo_trace <- tryCatch(as.numeric(model@training_stats$elbo), error = function(e) numeric(0))
  if (length(elbo_trace) == 0) elbo_trace <- get_elbo(model)
  finite_elbo <- elbo_trace[is.finite(elbo_trace)]

  n_iter <- length(elbo_trace)
  final_elbo <- if (length(finite_elbo) > 0) tail(finite_elbo, 1) else NA_real_
  n_factors <- ncol(get_factors(model)[[1]])

  tail_n <- max(10L, round(n_iter * 0.1))
  tail_elbo <- tail(finite_elbo, tail_n)
  elbo_rel_var <- if(length(tail_elbo) > 1) stats::var(tail_elbo) / (mean(tail_elbo)^2) else NA
  converged <- is.finite(elbo_rel_var) && elbo_rel_var < 1e-4

  diagnostics_list[[as.character(s)]] <- data.frame(
    seed = s, n_iter = n_iter, final_elbo = final_elbo, n_factors = n_factors, elbo_rel_var_tail = elbo_rel_var, converged = converged)
}
diagnostics_df <- do.call(rbind, diagnostics_list)
intermediate_csv(diagnostics_df, file.path(table_dir, "Model_Diagnostics.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Model selection using the modal number of retained factors
# ------------------------------------------------------------------------------
# Select among models retaining the modal factor count. Prefer a model
# passing the ELBO-tail stability criterion; otherwise use the highest ELBO
# within the same factor-count subset. This preserves the source selection rule.
modal_n <- as.integer(names(sort(table(diagnostics_df$n_factors), decreasing = TRUE))[1])
comparable <- diagnostics_df[diagnostics_df$n_factors == modal_n & !is.na(diagnostics_df$final_elbo), ]
converged_comparable <- comparable[comparable$converged %in% TRUE, ]

if (nrow(converged_comparable) > 0) {
  best_row <- converged_comparable[which.max(converged_comparable$final_elbo), ]
} else {
  best_row <- comparable[which.max(comparable$final_elbo), ]
}
best_seed <- best_row$seed
best_model <- trained_models[[as.character(best_seed)]]
# Preserve the selected model under a stable filename for downstream reuse.
selected_source <- file.path(model_dir, paste0("MOFA_seed_", best_seed, ".hdf5"))
selected_target <- file.path(model_dir, "MOFA_Selected_Model.hdf5")
if (!file.copy(selected_source, selected_target, overwrite = FALSE)) {
  stop("Could not archive the selected MOFA model: ", selected_source)
}
utils::write.csv(best_row, file.path(model_dir, "Selected_Model_Info.csv"), row.names = FALSE)
# Reload later with MOFA2::load_model(selected_target).

message("Selected model: Seed ", best_seed, " (n_iter=", best_row$n_iter, ", ELBO=", round(best_row$final_elbo, 1), ")")


