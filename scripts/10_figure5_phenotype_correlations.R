
pheno_labels <- c(
  "Bone_Femur_ash_pc"        = "Femur ash (%)",
  "Bone_Femur_ash_g"         = "Femur ash (g)",
  "Bone_Femur_Fracture_load" = "Fracture load",
  "Growth_BW_start_cage"     = "BW, start (g)",
  "Growth_BW_slaughter"      = "BW, slaughter (g)",
  "Growth_FI"                = "Feed intake (g)",
  "Growth_ADFI"              = "ADFI (g/day)"
)

pheno_cols <- names(pheno_labels)

# Import the seven phenotypic traits and align them by the unique animal identifier.
phenotypes <- read.csv(file.path(input_dir, "Growth_Bone_Phenotypes.csv"),
                       check.names = FALSE, stringsAsFactors = FALSE)
phenotypes$SampleID <- trimws(as.character(phenotypes$SampleID))
if (anyDuplicated(phenotypes$SampleID)) stop("Duplicate phenotype SampleIDs")
pd <- as.data.frame(plot_data)
ph <- as.data.frame(phenotypes)

pd$SampleID <- trimws(as.character(pd$SampleID))
ph$SampleID <- trimws(as.character(ph$SampleID))

if (anyDuplicated(pd$SampleID)) stop("Duplicated SampleID in plot_data.")
if (anyDuplicated(ph$SampleID)) stop("Duplicated SampleID in phenotypes.")

dat5 <- pd %>%
  select(SampleID, Strain, Timepoint, all_of(factor_names)) %>%
  inner_join(ph %>% select(SampleID, all_of(pheno_cols)), by = "SampleID") %>%
  mutate(
    Strain = factor(as.character(Strain), levels = c("LB", "LSL")),
    Timepoint = suppressWarnings(as.numeric(as.character(Timepoint))),
    Timepoint_factor = factor(Timepoint)
  ) %>%
  filter(Timepoint %in% c(16, 17, 18, 20, 21, 22, 23)) %>%
  mutate(across(all_of(c(factor_names, pheno_cols)), ~ suppressWarnings(as.numeric(.x)))) %>%
  mutate(across(all_of(c(factor_names, pheno_cols)), ~ ifelse(is.finite(.x), .x, NA_real_)))

cat("\n=== Figure 5 Data Matching Report ===\n")
cat("MOFA samples:", nrow(pd), "| Phenotype rows:", nrow(ph), "\n")
cat("Matched in final dataset:", nrow(dat5), "\n")
cat("=====================================\n")

COL_STRAIN <- c(LB = "#E41A1C", LSL = "#1B7837")

theme_pub <- theme_classic(base_size = 10) +
  theme(
    text = element_text(colour = "black"),
    axis.text = element_text(colour = "black", size = 9),
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    plot.subtitle = element_text(size = 9, colour = "grey30"),
    plot.tag = element_text(face = "bold", size = 14),
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9)
  )

# ------------------------------------------------------------------------------
# 2. PANEL A: POOLED CORRELATION HEATMAP
# ------------------------------------------------------------------------------
# Pooled, unadjusted Spearman correlations use pairwise complete hens.
# With eight retained factors and seven phenotypes, the manuscript family
# comprises 56 tests. These same FDRs are reused for Figure 6 and Table S5.
cor_list <- list()
for (f in factor_names) {
  for (p in pheno_cols) {
    x <- dat5[[f]]; y <- dat5[[p]]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) > 5 && stats::sd(x[ok]) > 0 && stats::sd(y[ok]) > 0) {
      ct <- stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
      cor_list[[paste(f, p)]] <- data.frame(
        Factor = f, Phenotype = p, n = sum(ok),
        rho = unname(ct$estimate), p_value = ct$p.value
      )
    }
  }
}
cor_df <- do.call(rbind, cor_list)
cor_df$FDR <- p.adjust(cor_df$p_value, method = "BH")
cor_df$Stars <- case_when(
  cor_df$FDR < 0.001 ~ "***",
  cor_df$FDR < 0.01  ~ "**",
  cor_df$FDR < 0.05  ~ "*",
  TRUE               ~ ""
)
intermediate_csv(cor_df, file.path(table_dir, "Fig5A_Pooled_Spearman_Correlations.csv"), row.names = FALSE)

pooled_all_factors <- cor_df


p5A_data <- cor_df %>%
  mutate(
    Factor = factor(Factor, levels = rev(factor_names)),
    Phenotype = factor(pheno_labels[Phenotype], levels = rev(pheno_labels)),
    Label = paste0(sprintf("%.2f", rho), Stars),
    Text_Color = ifelse(abs(rho) > 0.6, "white", "black")
  )

p5A <- ggplot(p5A_data, aes(x = Factor, y = Phenotype, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = Label, color = Text_Color), size = 2.8, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-0.8, 0.8), oob = scales::squish,
                       name = "Spearman \u03C1") +
  scale_x_discrete(position = "top", labels = function(x) sub("Factor", "F", x)) +
  labs(
    title = "Pooled, unadjusted Spearman correlations",
    x = NULL, y = NULL, tag = "a",
    caption = STAR_LEGEND
  ) +
  theme_pub +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right")

# ------------------------------------------------------------------------------
# 3. PANELS B & C: STRAIN-ASSOCIATED FACTOR BINNED MEANS (with direct LB/LSL labels)
# ------------------------------------------------------------------------------
binned_f1 <- function(p, tag = NULL) {
  d <- dat5 %>% filter(is.finite(.data[[strain_factor]]), is.finite(.data[[p]]))
  if (nrow(d) < 8) return(plot_spacer() + labs(tag = tag))

  # Bin into quartiles within each strain, t-based 95% CI
  d_binned <- d %>%
    group_by(Strain) %>%
    mutate(Bin = ntile(.data[[strain_factor]], 4)) %>%
    group_by(Strain, Bin) %>%
    summarise(
      x_mean = mean(.data[[strain_factor]], na.rm = TRUE),
      y_mean = mean(.data[[p]], na.rm = TRUE),
      n_bin  = sum(is.finite(.data[[p]])),
      y_sd   = sd(.data[[p]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      y_se   = y_sd / sqrt(n_bin),
      t_crit = ifelse(n_bin > 1, qt(0.975, df = n_bin - 1), NA_real_),
      y_lo   = y_mean - t_crit * y_se,
      y_hi   = y_mean + t_crit * y_se
    )

  # Rightmost bin per strain for direct LB/LSL text labels
  end_labels <- d_binned %>%
    group_by(Strain) %>%
    slice_max(Bin, n = 1) %>%
    ungroup()

  ggplot() +
    # Layer 1: Raw observations (light background context)
    geom_point(data = d, aes(x = .data[[strain_factor]], y = .data[[p]], color = Strain),
               size = 0.6, alpha = 0.10) +
    # Layer 2: Binned means with t-based 95% CI
    geom_errorbar(data = d_binned %>% filter(!is.na(y_lo)),
                  aes(x = x_mean, ymin = y_lo, ymax = y_hi, color = Strain),
                  width = 0.08, linewidth = 0.6) +
    geom_point(data = d_binned,
               aes(x = x_mean, y = y_mean, color = Strain), size = 2.2) +
    geom_line(data = d_binned,
              aes(x = x_mean, y = y_mean, color = Strain, group = Strain),
              linewidth = 0.9) +
    # Layer 3: Direct LB/LSL labels at the right end
    geom_text(data = end_labels,
              aes(x = x_mean, y = y_mean, color = Strain, label = Strain),
              hjust = -0.35, size = 3, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = COL_STRAIN) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    labs(title = pheno_labels[p], subtitle = { r <- pooled_all_factors %>% filter(Factor==strain_factor,Phenotype==p); sprintf("Pooled rho = %.2f%s",r$rho,r$Stars) }, x = paste(short_factor(strain_factor),"score"), y = pheno_labels[p], tag = tag) +
    theme_pub +
    theme(legend.position = "none",
          plot.title = element_text(size = 9, face = "plain"))
}

# Bone traits (Row 1)
p5B1 <- binned_f1("Bone_Femur_ash_pc",        "b")
p5B2 <- binned_f1("Bone_Femur_ash_g")
p5B3 <- binned_f1("Bone_Femur_Fracture_load")

# Growth traits (Row 2)
p5C1 <- binned_f1("Growth_BW_start_cage",     "c")
p5C2 <- binned_f1("Growth_BW_slaughter")
p5C3 <- binned_f1("Growth_FI")
p5C4 <- binned_f1("Growth_ADFI")

# ------------------------------------------------------------------------------
# 4. ASSEMBLE AND SAVE
# ------------------------------------------------------------------------------
top_row    <- p5A | p5B1 | p5B2 | p5B3
bottom_row <- p5C1 | p5C2 | p5C3 | p5C4

fig5 <- top_row / bottom_row +
  plot_layout(heights = c(1, 1), widths = c(1.6, 1, 1, 1)) +
  plot_annotation(
    title = "Figure 5. A strain-associated multi-omics axis",
    subtitle = "F2 primarily reflects strain identity; within-strain binned means reveal the dominant between-strain separation.",
    caption = paste0(
      "a: Pooled Spearman correlations. Stars: BH-FDR across 56 tests (* <0.05, ** <0.01, *** <0.001). ",
      "b-c: F2 scores binned into quartiles within each strain; error bars show t-based 95% CIs of bin means. ",
      "Colors: LB (red), LSL (dark green). Within-strain patterns are descriptive; pooled correlations may reflect strain differences."
    ),
    theme = theme(
      plot.title    = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 10),
      plot.caption  = element_text(size = 7.5, color = "grey30", hjust = 0)
    )
  )

ggsave(file.path(plot_dir, "Figure_5.pdf"), fig5, width = 18, height = 10, device = cairo_pdf)

message("Figure 5 saved successfully (binned means version).")
