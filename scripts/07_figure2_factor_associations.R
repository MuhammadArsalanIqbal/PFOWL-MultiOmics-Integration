# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 07 | Figure 2: variance explained and latent factor associations
#
# Show per-view variance explained, week-adjusted strain and strain-adjusted
# categorical-week associations, the selected strain factor and three strongest week-associated
# developmental profiles. Estimated means and confidence intervals come from
# the categorical interaction model.
# ==============================================================================

suppressPackageStartupMessages(library(scales))

message("\nGenerating Figure 2...")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)


# Prespecified prioritization: strongest significant adjusted strain factor,
# then three strongest significant adjusted categorical-week factors excluding it.
# Retain ALL factors in the overview and statistical exports.
strain_rank <- factor_stats_df %>% filter(is.finite(Strain_Adjusted_For_Week_FDR), Strain_Adjusted_For_Week_FDR < .05) %>% arrange(Strain_Adjusted_For_Week_FDR, Factor)
if (!nrow(strain_rank)) stop("No significant strain-associated factor; inspect factor statistics before continuing.")
strain_factor <- as.character(strain_rank$Factor[1])
week_rank <- factor_stats_df %>% filter(Factor != strain_factor, is.finite(Categorical_Week_FDR), Categorical_Week_FDR < .05) %>% arrange(Categorical_Week_FDR, Factor)
if (nrow(week_rank)<3L) stop("Fewer than three significant week-associated factors; inspect factor statistics before continuing.")
time_factors <- factor_names[factor_names %in% head(week_rank$Factor,3)]
short_factor <- function(x) sub("^Factor", "F", x)
factor_roles <- factor_stats_df %>% mutate(Role=case_when(Factor==strain_factor~"Strain prioritized",Factor %in% time_factors~"Week prioritized",TRUE~"Overview only"))
intermediate_csv(factor_roles,file.path(table_dir,"Factor_Selection.csv"),row.names=FALSE)
message("Selected strain factor: ",strain_factor,"; selected week factors: ",paste(time_factors,collapse=", "))

# PANEL A — Per-view variance explained (sequential blue scale)
ve <- MOFA2::get_variance_explained(best_model)$r2_per_factor[[1]]
var_df <- as.data.frame(as.table(ve))
colnames(var_df) <- c("Factor", "View", "Variance")
var_df <- var_df %>% mutate(Factor = as.character(Factor),
                            View = as.character(View),
                            Variance = as.numeric(Variance))
# Guard against a transposed variance matrix.
if (all(names(view_colors) %in% var_df$Factor) &&
    all(factor_names %in% var_df$View)) {
  var_df <- var_df %>% transmute(Factor = View, View = Factor, Variance)
}
if (!all(factor_names %in% var_df$Factor))
  stop("Variance matrix does not contain expected retained factor labels.")
if (!all(names(view_colors) %in% var_df$View))
  stop("Variance matrix view labels do not match view_colors; inspect unique(var_df$View).")
if (any(!is.finite(var_df$Variance)) || any(var_df$Variance < 0))
  stop("Variance-explained values must be finite and nonnegative.")
# MOFA2 r2_per_factor is conventionally reported in percent.
message("Variance-explained range: ", paste(range(var_df$Variance), collapse = " to "))
# Convert fractions to percentages only when the MOFA2 version returns fractions.
# Check original MOFA2 output units if all values are <= 1, because this is ambiguous.
# MOFA2 commonly reports percentages; no automatic conversion is applied.
var_df <- var_df %>% mutate(
  Factor = factor(Factor, levels = factor_names),
  View = factor(View, levels = rev(names(view_colors)))
)
intermediate_csv(var_df, file.path(table_dir, "Fig2A_Variance_Explained.csv"), row.names = FALSE)
max_var <- max(var_df$Variance)
if (max_var <= 0) stop("All variance-explained values are zero; cannot color heatmap.")
p_2a <- ggplot(var_df, aes(x = Factor, y = View, fill = Variance)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", Variance),
                colour = Variance >= 0.55 * max_var),
            size = 3.1, fontface = "bold") +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    values = c(0, 0.15, 0.4, 0.7, 1), limits = c(0, max_var),
    name = "Variance\nexplained (%)"
  ) +
  scale_x_discrete(labels = short_factor) +
  scale_y_discrete(labels = view_labels) +
  labs(title = "(a) Variance explained by latent factors", x = "Factor", y = NULL) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(face = "bold"),
        axis.text.y = element_text(size = 10),
        legend.position = "right", plot.title = element_text(face = "bold"))

# Panel B: factor-level association tests (BH-adjusted P-values).
intermediate_csv(factor_stats_df, file.path(table_dir, "Fig2B_Factor_Stats.csv"), row.names = FALSE)
bubble_df <- factor_stats_df %>%
  select(Factor, Strain = Strain_Adjusted_For_Week_FDR,
         Time = Categorical_Week_FDR) %>%
  pivot_longer(cols = c(Strain, Time), names_to = "Test", values_to = "FDR") %>%
  mutate(
    FDR = as.numeric(FDR),
    Test = factor(Test, levels = c("Strain", "Time"),
                  labels = c("Strain\n(Genetics)", "Time\n(Categorical Week)")),
    Log_FDR = ifelse(is.finite(FDR), -log10(pmax(FDR, 1e-300)), NA_real_),
    FDR_Text = fdr_stars(FDR),
    Factor = factor(Factor, levels = rev(factor_names))
  )
p_2b <- ggplot(bubble_df, aes(x = Test, y = Factor, size = Log_FDR, color = Test)) +
  geom_point(alpha = 0.7) +
  geom_text(aes(label = FDR_Text), color = "black", size = 2.7,
            fontface = "bold", vjust = -1.5, show.legend = FALSE) +
  scale_size_continuous(range = c(3, 12), name = "-log10(FDR)") +
  scale_color_manual(values = c("Strain\n(Genetics)" = "#E41A1C",
                                "Time\n(Categorical Week)" = "#377EB8")) +
  scale_y_discrete(labels=short_factor, expand = expansion(mult = c(0.1, 0.2))) +
  theme_classic(base_size = 14) +
  labs(title = "(b) Factor associations with strain and age", x = NULL, y = NULL) +
  theme(legend.position = "bottom", legend.title = element_text(size = 10),
        axis.text.x = element_text(face = "bold", size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        plot.title = element_text(face = "bold"))

# Panel C: distribution of the prioritized strain factor scores by strain.
selected_strain_fdr <- factor_stats_df$Strain_Adjusted_For_Week_FDR[
  factor_stats_df$Factor == strain_factor]
p_2c <- ggplot(plot_data, aes(x = Strain, y = .data[[strain_factor]], color = Strain, fill = Strain)) +
  geom_violin(alpha = 0.2, trim = FALSE, linewidth = 1) +
  geom_boxplot(width = 0.1, color = "black", alpha = 0.4, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
  scale_color_manual(values = strain_colors) +
  scale_fill_manual(values = strain_colors) +
  labs(title = paste0("(c) Strain-associated factor (",short_factor(strain_factor),")"),
       subtitle = paste("Adjusted strain BH-FDR:", format_original_fdr(selected_strain_fdr)),
       x = "Strain", y = paste0("Factor score (",short_factor(strain_factor),")")) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# Panels D–F: strain-specific age profiles from categorical interaction models;
# to avoid predict() masking by other loaded packages.
create_trajectory <- function(factor_name, panel_letter, fdr_val) {
  fit_cat <- stats::lm(
    stats::reformulate("Timepoint_factor * Strain", response = factor_name),
    data = plot_data
  )
  pred_data <- expand.grid(
    Timepoint_factor = factor(levels(plot_data$Timepoint_factor),
                              levels = levels(plot_data$Timepoint_factor)),
    Strain = factor(c("LB", "LSL"), levels = c("LB", "LSL"))
  )
  predictions <- as.data.frame(stats::predict.lm(
    fit_cat, newdata = pred_data, interval = "confidence"
  ))
  pred_data <- cbind(pred_data, predictions)
  pred_data$Timepoint_num <- as.numeric(as.character(pred_data$Timepoint_factor))

  ggplot(plot_data, aes(x = Timepoint, y = .data[[factor_name]])) +
    geom_jitter(aes(color = Strain), width = 0.15, alpha = 0.6, size = 2) +
    geom_line(data = pred_data,
              aes(x = Timepoint_num, y = fit, color = Strain, group = Strain),
              linewidth = 1.2, inherit.aes = FALSE) +
    geom_ribbon(data = pred_data,
                aes(x = Timepoint_num, ymin = lwr, ymax = upr,
                    fill = Strain, group = Strain),
                alpha = 0.2, color = NA, inherit.aes = FALSE) +
    scale_color_manual(values = strain_colors) +
    scale_fill_manual(values = strain_colors) +
    scale_x_continuous(breaks = sort(unique(plot_data$Timepoint))) +
    labs(title = paste0(panel_letter," Development-associated factor (",short_factor(factor_name),")"),
         subtitle = paste("Adjusted week BH-FDR:", format_original_fdr(fdr_val)),
         x = "Slaughter week", y = paste0("Factor score (",short_factor(factor_name),")")) +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(face = "bold"))
}

time_plots <- lapply(seq_along(time_factors),function(i) {
  f <- time_factors[i]
  create_trajectory(f,paste0("(",letters[i+3L],")"),factor_stats_df$Categorical_Week_FDR[match(f,factor_stats_df$Factor)])
})
p_2d <- time_plots[[1]]; p_2e <- time_plots[[2]]; p_2f <- time_plots[[3]]
# Keep a single strain legend in the bottom row.
for (i in seq_along(time_plots)) time_plots[[i]] <- time_plots[[i]] + theme(legend.position="bottom")
all_week_profiles <- lapply(factor_names,function(f) create_trajectory(f,"",factor_stats_df$Categorical_Week_FDR[match(f,factor_stats_df$Factor)]))
ggsave(file.path(supp_fig,"All_Factor_Week_Profiles.pdf"),wrap_plots(all_week_profiles,ncol=3,guides="collect") & theme(legend.position="bottom"),width=15,height=4*ceiling(length(factor_names)/3),device=cairo_pdf)

# Assemble Figure 2 in a three-column, two-row layout.
fig2_final <- ((p_2a | p_2b | p_2c) / wrap_plots(time_plots,ncol=3,guides="collect")) +
  plot_layout(heights = c(1, 1), widths = c(1, 1, 1)) +
  plot_annotation(
    title = "Figure 2. MOFA2 Factor Associations and Temporal Dynamics",
    subtitle = STAR_LEGEND,
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

ggsave(file.path(plot_dir, "Figure_2.pdf"), fig2_final,

       width = 20, height = 12, device = cairo_pdf)
message("Figure 2 saved successfully.")


