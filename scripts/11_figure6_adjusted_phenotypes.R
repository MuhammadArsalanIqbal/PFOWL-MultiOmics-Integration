# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 11 | Figure 6: developmental factors and body weight
#
# Reuse pooled F3/F6 Spearman estimates and the 56-test FDR family from Figure
# 5. Fit separate regressions of each phenotype on F3 or F6, strain and
# categorical week; standardize coefficients on the complete observations and
# correct the 14 adjusted tests separately. Preserve the exploratory joint-
# model Wald contrast for audit.
# ==============================================================================

# Figure 6 annotation convention:
# Panel A: original Spearman rho (numeric) PLUS stars; NO q in heatmap.
# Panels B-E: original Spearman rho AND original BH-FDR; no "q =" labels.
# Panel F: numeric BH-FDR ONLY for significant adjusted models.
# Panel A: rho and significance stars without numeric BH-FDR.
# Extremely small q values use scientific notation; never round to q=0.0000.
fmt_fig6_fdr <- function(q) {
  vapply(as.numeric(q), function(z) {
    if (!is.finite(z)) return("NA")
    if (z == 0) return("< 1e-300")
    # Figure 6 preserves up to six significant figures in tiny BH-FDR values.
    if (z < 0.001) return(formatC(z, format="e", digits=5))
    formatC(z, format="f", digits=4)
  }, character(1))
}

# FIGURE 6 | Development-associated phenotype associations
# Standardized joint contrast uses a t-based Wald test.
# Panel f displays horizontal confidence intervals.
# - t-based confidence intervals for binned means
# - "Pooled rho" annotation
# - Direct LB/LSL color labels on scatterplots
# - Title reflects growth (not temporal) interpretation
# ==============================================================================
suppressPackageStartupMessages({
  library(patchwork); library(broom); library(scales)
})

message("\nGenerating Figure 6: development-associated phenotype associations...")

# --- 1. ROBUST DATA PREPARATION ---
valid_weeks <- c(16, 17, 18, 20, 21, 22, 23)
pheno_cols <- c("Bone_Femur_ash_pc", "Bone_Femur_ash_g", "Bone_Femur_Fracture_load",
                "Growth_BW_start_cage", "Growth_BW_slaughter", "Growth_FI", "Growth_ADFI")
pheno_labels <- c(
  "Bone_Femur_ash_pc" = "Femur ash (%)", "Bone_Femur_ash_g" = "Femur ash (g)",
  "Bone_Femur_Fracture_load" = "Fracture load", "Growth_BW_start_cage" = "BW, start (g)",
  "Growth_BW_slaughter" = "BW, slaughter (g)", "Growth_FI" = "Feed intake (g)", "Growth_ADFI" = "ADFI (g/day)"
)
FOCUS_FACTORS <- c("Factor3", "Factor6")
N_TESTS <- length(FOCUS_FACTORS) * length(pheno_cols)

if (!exists("dat5")) {
  pd <- as.data.frame(plot_data); ph <- as.data.frame(phenotypes)
  pd$SampleID <- trimws(as.character(pd$SampleID)); ph$SampleID <- trimws(as.character(ph$SampleID))
  dat5 <- pd %>% select(SampleID, Strain, Timepoint, all_of(factor_names)) %>%
    inner_join(ph %>% select(SampleID, all_of(pheno_cols)), by = "SampleID")
}
dat5 <- dat5 %>%
  mutate(Strain = factor(as.character(Strain), levels = c("LB", "LSL")),
         Timepoint = suppressWarnings(as.numeric(as.character(Timepoint))),
         Timepoint_factor = factor(Timepoint, levels = valid_weeks)) %>% # categorical slaughter week
  filter(Timepoint %in% valid_weeks) %>%
  mutate(across(all_of(c(factor_names, pheno_cols)), ~ suppressWarnings(as.numeric(.x)))) %>%
  mutate(across(all_of(c(factor_names, pheno_cols)), ~ ifelse(is.finite(.x), .x, NA_real_)))

COL_STRAIN <- c(LB = "#E41A1C", LSL = "#1B7837")
theme_pub <- theme_classic(base_size = 10) +
  theme(text = element_text(colour = "black"), plot.title = element_text(face = "bold", size = 10.5, hjust = 0),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        plot.tag = element_text(face = "bold", size = 14),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9))

# --- 2. UNADJUSTED SPEARMAN CORRELATIONS ---
message("Computing unadjusted Spearman correlations...")
cor_list <- list()
for (f in FOCUS_FACTORS) {
  for (p in pheno_cols) {
    x <- dat5[[f]]; y <- dat5[[p]]; ok <- is.finite(x) & is.finite(y)
    if (sum(ok) > 5 && stats::sd(x[ok]) > 0 && stats::sd(y[ok]) > 0) {
      ct <- stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
      cor_list[[paste(f, p)]] <- data.frame(Factor = f, Phenotype = p, n = sum(ok),
                                            rho = unname(ct$estimate), p_value = ct$p.value, status = "ok")
    } else {
      cor_list[[paste(f, p)]] <- data.frame(Factor = f, Phenotype = p, n = sum(ok),
                                            rho = NA_real_, p_value = NA_real_, status = "not_estimable")
    }
  }
}
cor_df <- do.call(rbind, cor_list)
# Preserve the legacy 14-test pooled FDR for audit, but use the manuscript's
# pooled 56-test family from Figure 5 / Table S5 for Figure 6 annotations.
# The raw Spearman coefficients and P-values are not changed.
cor_df$Legacy_FDR_14 <- p.adjust(cor_df$p_value, method = "BH", n = N_TESTS)
pooled_fdr_lookup <- pooled_all_factors %>%
  transmute(Factor, Phenotype, N_check = n, Rho_check = rho,
            P_check = p_value, FDR = FDR)
cor_df <- left_join(cor_df, pooled_fdr_lookup, by = c("Factor", "Phenotype"))
ok_cor <- cor_df$status == "ok"
stopifnot(
  nrow(cor_df) == N_TESTS,
  all(cor_df$n[ok_cor] == cor_df$N_check[ok_cor]),
  isTRUE(all.equal(cor_df$rho[ok_cor], cor_df$Rho_check[ok_cor], tolerance = 1e-10)),
  isTRUE(all.equal(cor_df$p_value[ok_cor], cor_df$P_check[ok_cor], tolerance = 1e-10)),
  all(is.finite(cor_df$FDR[ok_cor]))
)
cor_df <- cor_df %>% select(-N_check, -Rho_check, -P_check)
intermediate_csv(cor_df, file.path(table_dir, "Figure6_Pooled_FDR_Comparison.csv"), row.names = FALSE)
cor_df$Stars <- case_when(cor_df$FDR < 0.001 ~ "***", cor_df$FDR < 0.01 ~ "**",
                          cor_df$FDR < 0.05 ~ "*", TRUE ~ "")

# --- 3. PANEL A: UNADJUSTED HEATMAP ---
message("Building Panel A: Unadjusted heatmap...")
p6A_data <- cor_df %>%
  filter(status == "ok") %>%
  mutate(Factor = factor(Factor, levels = FOCUS_FACTORS, labels = c("Factor 3", "Factor 6")),
         Phenotype = factor(pheno_labels[Phenotype], levels = rev(pheno_labels)),
         Label = paste0(sprintf("%.2f", rho), ifelse(Stars=="", "", paste0("\n", Stars))),
         Text_Color = ifelse(abs(rho) > 0.6, "white", "black"))

p6A <- ggplot(p6A_data, aes(x = Factor, y = Phenotype, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = Label, color = Text_Color), size = 3, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-0.6, 0.6), oob = scales::squish, name = "Spearman \u03C1") +
  scale_x_discrete(position = "top") +
  labs(title = "Unadjusted Spearman", x = NULL, y = NULL, tag = "a") +
  theme_pub + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                    axis.text.x.top = element_text(face = "bold", size = 9, angle = 0, hjust = 0.5),
                    axis.text.y = element_text(size = 8.5), legend.position = "right")

# --- 4. HELPER: SCATTERPLOT WITH t-CI AND DIRECT LB/LSL LABELS ---
make_scatter <- function(factor_name, pheno_col, tag, subtitle_txt) {
  d <- dat5 %>% filter(is.finite(.data[[factor_name]]), is.finite(.data[[pheno_col]]))

  # Pooled Spearman rho and its BH-FDR from the full 56-test family.
  rho_row <- cor_df %>% filter(Factor == factor_name, Phenotype == pheno_col)
  label_txt <- if (nrow(rho_row) == 1) {
    paste0("Spearman rho = ", sprintf("%.2f", rho_row$rho),
           "\nBH-FDR = ", fmt_fig6_fdr(rho_row$FDR))
  } else "Spearman rho = NA\nBH-FDR = NA"

  # Bin into quartiles per strain, t-based CI
  d_binned <- d %>%
    group_by(Strain) %>%
    mutate(Bin = ntile(.data[[factor_name]], 4)) %>%
    group_by(Strain, Bin) %>%
    summarise(
      x_mean = mean(.data[[factor_name]], na.rm = TRUE),
      y_mean = mean(.data[[pheno_col]], na.rm = TRUE),
      n_bin  = sum(is.finite(.data[[pheno_col]])),
      y_sd   = sd(.data[[pheno_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      y_se   = y_sd / sqrt(n_bin),
      t_crit = ifelse(n_bin > 1, qt(0.975, df = n_bin - 1), NA_real_),
      y_lo   = y_mean - t_crit * y_se,
      y_hi   = y_mean + t_crit * y_se
    )

  # Extract rightmost bin per strain for direct LB/LSL labels
  end_labels <- d_binned %>%
    group_by(Strain) %>%
    slice_max(Bin, n = 1) %>%
    ungroup()

  ggplot() +
    # Layer 1: raw dots
    geom_point(data = d, aes(x = .data[[factor_name]], y = .data[[pheno_col]], color = Strain),
               size = 0.7, alpha = 0.15) +
    # Layer 2: binned means with t-based 95% CI
    geom_errorbar(data = d_binned %>% filter(!is.na(y_lo)),
                  aes(x = x_mean, ymin = y_lo, ymax = y_hi, color = Strain),
                  width = 0.12, linewidth = 0.7) +
    # Layer 3: binned mean points
    geom_point(data = d_binned,
               aes(x = x_mean, y = y_mean, color = Strain),
               size = 2.5) +
    # Layer 4: connecting line
    geom_line(data = d_binned,
              aes(x = x_mean, y = y_mean, color = Strain, group = Strain),
              linewidth = 0.9) +
    # Layer 5: Direct LB/LSL labels at the rightmost bin
    geom_text(data = end_labels,
              aes(x = x_mean, y = y_mean, color = Strain, label = Strain),
              hjust = -0.4, size = 3.2, fontface = "bold", show.legend = FALSE) +
    # Display the pooled Spearman coefficient and its BH-adjusted P-value.
    annotate("label", x = Inf, y = Inf, label = label_txt,
             hjust = 1.05, vjust = 1.2, size = 2.1, fill = "white", label.size = 0) +
    scale_color_manual(values = COL_STRAIN) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.18))) +  # extra right room for LB/LSL text
    labs(title = tag, subtitle = subtitle_txt,
         x = paste(sub("Factor", "Factor ", factor_name), "score"),
         y = pheno_labels[pheno_col]) +
    theme_pub + theme(legend.position = "none", plot.title = element_text(size = 9))
}

# --- 5. BUILD PANELS B, C, D, E ---
message("Building Panels B, C, D, E...")

p6B <- make_scatter("Factor3", "Growth_BW_slaughter", "b. F3 vs Slaughter BW", "Binned means \u00B1 t-CI; labels show strain")
p6C <- make_scatter("Factor6", "Growth_BW_slaughter", "c. F6 vs Slaughter BW", "Binned means \u00B1 t-CI; labels show strain")
p6D <- make_scatter("Factor3", "Growth_BW_start_cage", "d. F3 vs Start BW", "Binned means \u00B1 t-CI; labels show strain")
p6E <- make_scatter("Factor6", "Growth_BW_start_cage", "e. F6 vs Start BW", "Binned means \u00B1 t-CI; labels show strain")

# --- 6. ADJUSTED REGRESSION MODELS ---
message("Fitting adjusted regression models...")
adj_list <- list()
for (f in FOCUS_FACTORS) {
  for (p in pheno_cols) {
    res <- data.frame(Factor = f, Phenotype = p, N = NA_integer_,
                      Beta_raw = NA_real_, CI_Low_raw = NA_real_, CI_High_raw = NA_real_,
                      Beta_Std = NA_real_, CI_Low_Std = NA_real_, CI_High_Std = NA_real_,
                      p_value = NA_real_, status = "not_attempted")
    d_mod <- dat5 %>% filter(is.finite(.data[[f]]), is.finite(.data[[p]]),
                             !is.na(Strain), !is.na(Timepoint_factor)) %>% droplevels()
    if (nrow(d_mod) >= 10 && stats::sd(d_mod[[f]], na.rm = TRUE) > 0 &&
        stats::sd(d_mod[[p]], na.rm = TRUE) > 0) {
      fit <- tryCatch(stats::lm(reformulate(c("Strain", "Timepoint_factor", f), response = p),
                                data = d_mod), error = function(e) NULL)
      if (!is.null(fit)) {
        co <- coef(summary(fit))
        if (f %in% rownames(co) && !is.na(co[f, "Estimate"])) {
          ci <- tryCatch(stats::confint(fit)[f, ], error = function(e) c(NA, NA))
          sd_f <- stats::sd(d_mod[[f]], na.rm = TRUE); sd_p <- stats::sd(d_mod[[p]], na.rm = TRUE)
          res$N <- nrow(d_mod)
          res$Beta_raw <- co[f, "Estimate"]
          res$CI_Low_raw <- ci[1]; res$CI_High_raw <- ci[2]
          res$Beta_Std <- (res$Beta_raw * sd_f) / sd_p
          res$CI_Low_Std <- (ci[1] * sd_f) / sd_p
          res$CI_High_Std <- (ci[2] * sd_f) / sd_p
          res$p_value <- co[f, "Pr(>|t|)"]
          res$status <- "ok"
        }
      }
    }
    adj_list[[paste(f, p)]] <- res
  }
}
adj_df <- do.call(rbind, adj_list)
adj_df$FDR <- p.adjust(adj_df$p_value, method = "BH", n = N_TESTS)
adj_df$Significant <- !is.na(adj_df$FDR) & adj_df$FDR < 0.05

# Adjusted regression: standardized coefficients and 95% confidence intervals.
message("Building Panel F: Adjusted forest plot...")
p6F_data <- adj_df %>%
  filter(status == "ok") %>%
  mutate(Phenotype = factor(pheno_labels[Phenotype], levels = pheno_labels),
         Factor = factor(Factor, levels = rev(FOCUS_FACTORS), labels = c("Factor 6", "Factor 3")),
         Sig_Label = ifelse(is.finite(FDR) & FDR < 0.05,
                            paste0("BH-FDR = ", fmt_fig6_fdr(FDR)), ""),
         Sig_Class = ifelse(is.finite(FDR) & FDR < 0.05, "Significant", "Not significant"))

p6F <- ggplot(p6F_data, aes(x = Beta_Std, y = Factor, color = Sig_Class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  # FIX: use geom_segment for horizontal CI bars
  geom_segment(aes(x = CI_Low_Std, xend = CI_High_Std, y = Factor, yend = Factor),
               linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_text(aes(label=Sig_Label),nudge_y=0.20,size=2.5,show.legend=FALSE) +
  facet_wrap(~ Phenotype, nrow = 1, scales = "fixed") +
  scale_color_manual(values = c("Significant"="#6A3D9A",
                                "Not significant"="grey60"),name=NULL) +
  labs(title = "Adjusted associations (Phenotype ~ Factor + Strain + Week)",
       subtitle = "Standardized coefficients (95% CI); BH-FDR printed only when < 0.05",
       x = "Standardized regression coefficient (95% CI)", y = NULL, tag = "f") +
  theme_pub + theme(panel.grid.major.y = element_line(colour = "grey92"),
                    legend.position = "bottom")

# --- 8. JOINT MODEL: STANDARDIZED t-BASED WALD CONTRAST ---
# Exploratory supporting analysis, not one of the 14 adjusted regressions
# reported in the manuscript. The direct joint-model contrast has no BH-FDR
# assigned from either manuscript test family.
message("Building joint F3+F6 model with standardized contrast...")

d_joint <- dat5 %>%
  filter(is.finite(Factor3), is.finite(Factor6),
         is.finite(Growth_BW_slaughter), !is.na(Strain),
         !is.na(Timepoint_factor)) %>%
  droplevels() %>%
  mutate(
    Factor3_z = as.numeric(scale(Factor3)),
    Factor6_z = as.numeric(scale(Factor6))
  )

fit_joint <- stats::lm(Growth_BW_slaughter ~ Factor3_z + Factor6_z + Strain + Timepoint_factor,
                       data = d_joint)
b <- coef(fit_joint)
V <- vcov(fit_joint)
df_res <- df.residual(fit_joint)

if (all(c("Factor3_z", "Factor6_z") %in% names(b)) &&
    all(is.finite(b[c("Factor3_z", "Factor6_z")]))) {

  L <- rep(0, length(b)); names(L) <- names(b)
  L["Factor3_z"] <- 1
  L["Factor6_z"] <- -1

  est_diff <- as.numeric(sum(L * b))
  se_diff  <- sqrt(as.numeric(t(L) %*% V %*% L))
  t_stat   <- est_diff / se_diff
  p_diff   <- 2 * pt(-abs(t_stat), df = df_res)
  ci_diff  <- est_diff + c(-1, 1) * qt(0.975, df = df_res) * se_diff

  cat("\n=== Joint model: standardized F3 vs F6 contrast ===\n")
  cat(sprintf("N = %d; residual df = %d\n", nrow(d_joint), df_res))
  cat(sprintf("Beta(F3 per SD) = %.3f\n", b["Factor3_z"]))
  cat(sprintf("Beta(F6 per SD) = %.3f\n", b["Factor6_z"]))
  cat(sprintf("Difference (F3 - F6) = %.3f\n", est_diff))
  cat(sprintf("95%% CI for difference = %.3f to %.3f\n", ci_diff[1], ci_diff[2]))
  cat(sprintf("Wald t-test p = %.4g\n", p_diff))

  # Save the joint contrast
  intermediate_csv(data.frame(
    Comparison = "Factor3_z vs Factor6_z (standardized joint model)",
    Beta_F3 = b["Factor3_z"], Beta_F6 = b["Factor6_z"],
    Diff = est_diff, SE_Diff = se_diff, CI_Low = ci_diff[1], CI_High = ci_diff[2],
    t_stat = t_stat, df_residual = df_res, p_value = p_diff, N = nrow(d_joint)
  ), file.path(table_dir, "Fig6_Joint_Contrast.csv"), row.names = FALSE)

} else {
  warning("The joint model could not estimate both factor coefficients.")
  p_diff <- NA_real_
}

# --- 9. DYNAMIC SUBTITLE AND CONTRAST NOTE ---
chk_f3 <- adj_df %>% filter(Factor == "Factor3", Phenotype == "Growth_BW_slaughter")
chk_f6 <- adj_df %>% filter(Factor == "Factor6", Phenotype == "Growth_BW_slaughter")
f3_sig <- nrow(chk_f3) == 1 && !is.na(chk_f3$FDR) && chk_f3$FDR < 0.05
f6_sig <- nrow(chk_f6) == 1 && !is.na(chk_f6$FDR) && chk_f6$FDR < 0.05

if (f3_sig && !f6_sig) {
  dyn_sub <- "Factor 3 retains an adjusted association with slaughter weight; Factor 6 does not pass the FDR threshold."
} else if (f3_sig && f6_sig) {
  dyn_sub <- "Both Factor 3 and Factor 6 retain adjusted associations with slaughter weight."
} else {
  dyn_sub <- "Neither factor retains an adjusted association with slaughter weight at FDR < 0.05."
}

# Format the exploratory joint-model contrast only when estimable.
contrast_note <- if (is.na(p_diff)) {
  " (Direct standardized coefficient contrast not estimable)"
} else if (p_diff > 0.05) {
  sprintf(" (Standardized contrast F3 vs F6: Wald t-test p = %.2f, not significant)", p_diff)
} else {
  sprintf(" (Standardized contrast F3 vs F6: Wald t-test p = %.3g)", p_diff)
}

# --- 10. ASSEMBLE FIGURE 6 ---
message("Assembling Figure 6...")

row1 <- p6A | p6B | p6C | p6D | p6E
row2 <- p6F

fig6 <- row1 / row2 +
  plot_layout(heights = c(1, 1.2), widths = c(1.2, 1, 1, 1, 1)) +
  plot_annotation(
    title = "Figure 6. Growth-associated patterns captured by Factors 3 and 6",
    subtitle = dyn_sub,
    caption = paste0(
      "a: Unadjusted pooled Spearman rho and BH-FDR stars only; no numeric FDR (56-test pooled family). ",
      "b-e: Quartile-binned factor scores within each strain with t-based 95% CI; original pooled Spearman rho and BH-FDR annotated. ",
      "Colors: LB (red), LSL (dark green). ",
      "f: Standardized coefficients (95% CI), adjusted for strain and categorical slaughter week; numeric BH-FDR shown only for significant associations (14 planned tests)."
    ),
    theme = theme(plot.title = element_text(size = 14, face = "bold"),
                  plot.subtitle = element_text(size = 10),
                  plot.caption = element_text(size = 7.5, color = "grey30"))
  )

ggsave(file.path(plot_dir, "Figure_6.pdf"), fig6, width = 20, height = 11, device = cairo_pdf)

message("Figure 6 saved successfully.")
