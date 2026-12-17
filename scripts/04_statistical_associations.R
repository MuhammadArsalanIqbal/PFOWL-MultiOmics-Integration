# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 04 | Strain and developmental associations
#
# Test latent factor scores and individual features using linear models,
# nested-model F-tests and separate Benjamini–Hochberg correction families.
# Retain the original minimum-observation and cell-coverage rules.
# ==============================================================================

# Factor-score associations: compare nested linear models by F-tests.
#   Linear age:       Strain vs centered week + Strain
#   Categorical age: Strain vs categorical week + Strain
#   Adjusted strain: categorical week vs categorical week + Strain
#   Interaction:     additive vs corresponding interaction model
# Adjust P-values across retained factors separately for the four specified
# test families; continuous age × strain interaction P-values remain unadjusted.
message("Factor-score statistical tests...")
test_factor_scores <- function(f_best, metadata) {
factors_df <- as.data.frame(f_best); factors_df$SampleID <- rownames(factors_df)
stopifnot(!anyDuplicated(rownames(f_best)), setequal(rownames(f_best),metadata$SampleID))
match_idx <- match(factors_df$SampleID, metadata$SampleID)
plot_data <- cbind(factors_df, metadata[match_idx, setdiff(names(metadata), "SampleID")])

factor_names <- colnames(f_best)
factor_stats <- list()

for (f in factor_names) {
  fit_lin_red <- stats::lm(reformulate("Strain", response = f), data = plot_data)
  fit_lin_add <- stats::lm(reformulate(c("Timepoint_c", "Strain"), response = f), data = plot_data)
  fit_lin_int <- stats::lm(reformulate(c("Timepoint_c * Strain"), response = f), data = plot_data)
  p_lin_age <- stats::anova(fit_lin_red, fit_lin_add)$`Pr(>F)`[2]
  p_lin_int <- stats::anova(fit_lin_add, fit_lin_int)$`Pr(>F)`[2]

  fit_cat_week_only <- stats::lm(reformulate("Timepoint_factor", response = f), data = plot_data)
  fit_cat_strain_only <- stats::lm(reformulate("Strain", response = f), data = plot_data)
  fit_cat_add <- stats::lm(reformulate(c("Timepoint_factor", "Strain"), response = f), data = plot_data)
  fit_cat_int <- stats::lm(reformulate(c("Timepoint_factor * Strain"), response = f), data = plot_data)

  p_cat_week <- stats::anova(fit_cat_strain_only, fit_cat_add)$`Pr(>F)`[2]
  p_strain_adj <- stats::anova(fit_cat_week_only, fit_cat_add)$`Pr(>F)`[2]
  p_cat_int <- stats::anova(fit_cat_add, fit_cat_int)$`Pr(>F)`[2]

  strain_coef <- tidy(fit_lin_add, conf.int = TRUE) %>% filter(term == "StrainLSL")

  factor_stats[[f]] <- data.frame(
    Factor = f, Linear_Age_p = p_lin_age, Linear_Interaction_p = p_lin_int,
    Categorical_Week_p = p_cat_week, Categorical_Interaction_p = p_cat_int,
    Strain_Adjusted_For_Week_p = p_strain_adj,
    Strain_Effect_MeanAge = if(nrow(strain_coef)>0) strain_coef$estimate else NA,
    Strain_CI_Lower = if(nrow(strain_coef)>0) strain_coef$conf.low else NA,
    Strain_CI_Upper = if(nrow(strain_coef)>0) strain_coef$conf.high else NA)
}
factor_stats_df <- do.call(rbind, factor_stats)
factor_stats_df$Linear_Age_FDR <- p.adjust(factor_stats_df$Linear_Age_p, method = "BH")
factor_stats_df$Categorical_Week_FDR <- p.adjust(factor_stats_df$Categorical_Week_p, method = "BH")
factor_stats_df$Categorical_Interaction_FDR <- p.adjust(factor_stats_df$Categorical_Interaction_p, method = "BH")
factor_stats_df$Strain_Adjusted_For_Week_FDR <- p.adjust(factor_stats_df$Strain_Adjusted_For_Week_p, method = "BH")
return(list(stats=factor_stats_df, plot_data=plot_data))
}
selected_tests <- test_factor_scores(f_best, metadata)
factor_names <- colnames(f_best)
plot_data <- selected_tests$plot_data
factor_stats_df <- selected_tests$stats
intermediate_csv(factor_stats_df, file.path(table_dir, "Factor_Score_Statistics.csv"), row.names = FALSE)

# Feature-level associations: repeat the same model comparisons for each
# measured feature, using its own complete observations. Pool feature P-values
# across all views and apply BH separately for each reported effect.
message("Feature-level discovery...")
discovery_stats <- list()

for (v in names(data_list)) {
  mat <- data_list[[v]]
  for (feat in rownames(mat)) {
    expr <- as.numeric(mat[feat, ])
    df_feat <- data.frame(SampleID = colnames(mat), Expression = expr)
    match_idx <- match(df_feat$SampleID, metadata$SampleID)
    df_feat <- cbind(df_feat, metadata[match_idx, c("Timepoint", "Timepoint_c", "Timepoint_factor", "Strain")])
    df_feat <- df_feat[complete.cases(df_feat), ]

    if (nrow(df_feat) < 5 || !is.finite(stats::var(df_feat$Expression)) || stats::var(df_feat$Expression) == 0) next

    fit_lin_red <- stats::lm(Expression ~ Strain, data = df_feat)
    fit_lin_add <- stats::lm(Expression ~ Timepoint_c + Strain, data = df_feat)
    fit_lin_int <- stats::lm(Expression ~ Timepoint_c * Strain, data = df_feat)
    p_lin_age <- tryCatch(stats::anova(fit_lin_red, fit_lin_add)$`Pr(>F)`[2], error = function(e) NA)
    p_lin_int <- tryCatch(stats::anova(fit_lin_add, fit_lin_int)$`Pr(>F)`[2], error = function(e) NA)
    tidy_lin <- tidy(fit_lin_add, conf.int = TRUE)
    slope_row <- tidy_lin %>% filter(term == "Timepoint_c")
    strain_row <- tidy_lin %>% filter(term == "StrainLSL")

    p_strain_adj <- NA_real_; p_cat_week <- NA_real_; p_cat_int <- NA_real_
    cell_counts <- table(df_feat$Timepoint, df_feat$Strain)
    # Preserve the source script's conservative residual-sample-size guard
    # (not the exact residual degrees of freedom of the additive model).
    residual_df_add <- nrow(df_feat) - length(cell_counts) - 1
    categorical_valid <- all(cell_counts >= 2) && residual_df_add >= 5

    if (categorical_valid) {
      fit_cat_week_only <- stats::lm(Expression ~ factor(Timepoint), data = df_feat)
      fit_cat_strain_only <- stats::lm(Expression ~ Strain, data = df_feat)
      fit_cat_add <- stats::lm(Expression ~ factor(Timepoint) + Strain, data = df_feat)
      fit_cat_int <- stats::lm(Expression ~ factor(Timepoint) * Strain, data = df_feat)

      p_cat_week <- tryCatch(stats::anova(fit_cat_strain_only, fit_cat_add)$`Pr(>F)`[2], error = function(e) NA)
      p_strain_adj <- tryCatch(stats::anova(fit_cat_week_only, fit_cat_add)$`Pr(>F)`[2], error = function(e) NA)
      p_cat_int <- tryCatch(stats::anova(fit_cat_add, fit_cat_int)$`Pr(>F)`[2], error = function(e) NA)
    }

    discovery_stats[[paste(v, feat)]] <- data.frame(
      View = v, Feature = feat, N = nrow(df_feat), Timepoint_Slope = if(nrow(slope_row)>0) slope_row$estimate else NA,
      Timepoint_CI_Lower = if(nrow(slope_row)>0) slope_row$conf.low else NA, Timepoint_CI_Upper = if(nrow(slope_row)>0) slope_row$conf.high else NA,
      Timepoint_p = p_lin_age, Strain_Effect = if(nrow(strain_row)>0) strain_row$estimate else NA,
      Strain_CI_Lower = if(nrow(strain_row)>0) strain_row$conf.low else NA, Strain_CI_Upper = if(nrow(strain_row)>0) strain_row$conf.high else NA,
      Strain_p = if(nrow(strain_row)>0) strain_row$p.value else NA, Linear_Interaction_p = p_lin_int,
      Categorical_Valid = categorical_valid, Categorical_Week_p = p_cat_week, Categorical_Interaction_p = p_cat_int, Strain_Adjusted_For_Week_p = p_strain_adj)
  }
}
discovery_df <- do.call(rbind, discovery_stats)
discovery_df$Timepoint_FDR <- p.adjust(discovery_df$Timepoint_p, method = "BH")
discovery_df$Strain_FDR <- p.adjust(discovery_df$Strain_p, method = "BH")
discovery_df$Categorical_Week_FDR <- p.adjust(discovery_df$Categorical_Week_p, method = "BH")
discovery_df$Categorical_Interaction_FDR <- p.adjust(discovery_df$Categorical_Interaction_p, method = "BH")
discovery_df$Strain_Adjusted_For_Week_FDR <- p.adjust(discovery_df$Strain_Adjusted_For_Week_p, method = "BH")
intermediate_csv(discovery_df, file.path(table_dir, "Feature_Level_Discovery_Statistics.csv"), row.names = FALSE)


