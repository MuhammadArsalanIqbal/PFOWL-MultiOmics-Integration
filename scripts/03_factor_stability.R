# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 03 | Factor stability across random seeds
#
# Use one-to-one Hungarian matching to maximize absolute Pearson correlation
# between corresponding factor scores. Report unmatched and undefined pairs
# explicitly; sign changes do not imply instability.
# ==============================================================================

message("Hungarian factor matching with explicit diagnostics...")
f_best <- get_factors(best_model)[[1]]
stability_list <- list(); stability_pairwise <- list()
for (s in setdiff(seeds_to_test, best_seed)) {
  f_seed <- get_factors(trained_models[[as.character(s)]])[[1]]
  stopifnot(!anyDuplicated(rownames(f_best)), !anyDuplicated(rownames(f_seed)),
            setequal(rownames(f_best), rownames(f_seed)))
  f_seed <- f_seed[rownames(f_best), , drop=FALSE]
  cc <- stats::cor(f_best, f_seed, use="pairwise.complete.obs")
  nb <- nrow(cc); ns <- ncol(cc)
  # Add dummy rows AND columns so undefined pairs need never be forced.
  # Nonnegative costs avoid solver issues with negative objective coefficients.
  # Valid matches cost 1-|r|; unmatched costs 2 per endpoint; invalid costs 10.
  cost <- matrix(0, nb+ns, nb+ns)
  cost[seq_len(nb),seq_len(ns)] <- ifelse(is.finite(cc),1-abs(cc),10)
  cost[seq_len(nb),ns+seq_len(nb)] <- 2
  cost[nb+seq_len(ns),seq_len(ns)] <- 2
  fit <- lpSolve::lp.assign(cost,direction="min")
  if(fit$status != 0) stop("Hungarian solver failed for seed ",s,": ",fit$status)
  sol <- fit$solution > 0.5
  stopifnot(all(rowSums(sol)==1),all(colSums(sol)==1))
  pairs <- as.data.frame(as.table(cc),stringsAsFactors=FALSE)
  names(pairs) <- c("Best_Factor","Seed_Factor","Signed_Cor")
  pairs$Seed <- paste0("Seed",s)
  stability_pairwise[[as.character(s)]] <- pairs
  for(i in seq_len(nb)) {
    j <- which(sol[i,]); matched <- j<=ns && is.finite(cc[i,j])
    status <- if(matched) "Matched" else if(!any(is.finite(cc[i,]))) "Undefined correlations" else "Unmatched (one-to-one assignment)"
    stability_list[[length(stability_list)+1L]] <- data.frame(
      Seed=paste0("Seed",s),Best_Factor=colnames(f_best)[i],
      Seed_Factor=if(matched) colnames(f_seed)[j] else NA_character_,
      Signed_Cor=if(matched) cc[i,j] else NA_real_,Status=status,
      Reference_N_Factors=nb,Seed_N_Factors=ns,
      Max_Absolute_r=if(any(is.finite(cc[i,]))) max(abs(cc[i,]),na.rm=TRUE) else NA_real_)
  }
}
stability <- bind_rows(stability_list)
stopifnot(nrow(stability)==ncol(f_best)*(length(seeds_to_test)-1L))
supplement_csv(stability,"S13_Factor_Stability.csv")
utils::write.csv(bind_rows(stability_pairwise),file.path(table_dir,"Factor_Stability_All_Pairs.csv"),row.names=FALSE)
print(diagnostics_df[,c("seed","n_factors")]); print(with(stability,table(Seed,Status)))


