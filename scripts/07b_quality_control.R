# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 07b | One QC workbook (no extra plots, no retraining)
# ============================================================================== 
# Uses the aligned input matrices and the five fitted models from modules 00-07.
# PCA mean-imputes occasional missing measurements only in observed samples.
# This imputation is diagnostic ONLY and does not change MOFA input or inference.
message("Generating the consolidated QC workbook...")

qc_cor <- function(x,y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok)<3L || sd(x[ok])==0 || sd(y[ok])==0) return(NA_real_)
  stats::cor(x[ok], y[ok])
}
qc_pca <- function(mat, exclude=character(), complete_features=FALSE) {
  x <- t(mat[!rownames(mat) %in% exclude,,drop=FALSE])
  x <- x[rowSums(is.finite(x))>0L,,drop=FALSE]
  if(complete_features) x <- x[,colSums(!is.finite(x))==0L,drop=FALSE]
  keep <- apply(x,2,function(z) sum(is.finite(z))>=2L && sd(z,na.rm=TRUE)>0)
  x <- x[,keep,drop=FALSE]
  stopifnot(nrow(x)>2L,ncol(x)>1L)
  global_mean <- rowMeans(x,na.rm=TRUE)
  x[!is.finite(x)] <- NA_real_
  for(j in seq_len(ncol(x))) x[is.na(x[,j]),j] <- mean(x[,j],na.rm=TRUE)
  p <- stats::prcomp(x, center=TRUE, scale.=FALSE)
  ve <- 100*p$sdev^2/sum(p$sdev^2)
  # Orient PC1 towards the average observed standardized expression for readability.
  # PCA and MOFA signs are otherwise arbitrary.
  r <- qc_cor(p$x[,1],global_mean)
  if(is.finite(r) && r<0) {p$x[,1] <- -p$x[,1]; p$rotation[,1] <- -p$rotation[,1]}
  list(pca=p, variance=ve, mean=global_mean, n=nrow(x), p=ncol(x))
}

# Input coverage, feature-level standardization and sample identifiers.
input_qc <- bind_rows(lapply(names(data_list),function(v) {
  m <- data_list[[v]]
  observed <- colSums(is.finite(m))>0L
  a <- m[,observed,drop=FALSE]
  means <- rowMeans(a,na.rm=TRUE); sds <- apply(a,1,sd,na.rm=TRUE)
  data.frame(View=v,Features=nrow(m),Hens_with_data=sum(observed),
             Hens_without_view=sum(!observed),Missing_within_view=sum(!is.finite(a)),
             Missing_within_view_pct=100*mean(!is.finite(a)),
             Max_abs_feature_mean=max(abs(means)),Max_abs_SD_minus_1=max(abs(sds-1)),
             Sample_IDs_aligned=identical(colnames(m),metadata$SampleID),
             Input_MD5=unname(tools::md5sum(file.path(input_dir,data_files[v]))))
}))

# Independent PCA of the five views.
qc_pcas <- lapply(data_list,qc_pca)
pca_summary <- bind_rows(lapply(names(qc_pcas),function(v) {
  z <- qc_pcas[[v]]; w <- z$pca$rotation[,1]
  data.frame(View=v,Hens=z$n,Features=z$p,PC1_pct=z$variance[1],PC2_pct=z$variance[2],
             PC1_positive=sum(w>0),PC1_negative=sum(w<0),PC1_zero=sum(w==0),
             PC1_vs_observed_feature_mean_r=qc_cor(z$pca$x[,1],z$mean))
}))
pca_loadings <- bind_rows(lapply(names(qc_pcas),function(v) {
  p <- qc_pcas[[v]]$pca
  data.frame(View=v,Feature=rownames(p$rotation),PC1=p$rotation[,1],PC2=p$rotation[,2])
}))
pca_scores <- bind_rows(lapply(names(qc_pcas),function(v) {
  z <- qc_pcas[[v]]
  data.frame(View=v,SampleID=rownames(z$pca$x),PC1=z$pca$x[,1],PC2=z$pca$x[,2],
             Observed_feature_mean=as.numeric(z$mean))
})) %>% left_join(metadata %>% select(SampleID,Strain,Timepoint),by="SampleID")

# Actual fitted-model weights, not PCA loading signs. Magnitude matters too.
weight_signs <- valid_weights %>% group_by(View,Factor) %>% summarise(
  N_finite=sum(is.finite(Weight)), Positive=sum(Weight>0 & is.finite(Weight),na.rm=TRUE),
  Negative=sum(Weight<0 & is.finite(Weight),na.rm=TRUE), Zero=sum(Weight==0,na.rm=TRUE),
  Near_zero_1e_8=sum(abs(Weight)<=1e-8,na.rm=TRUE),
  Positive_absolute_weight_share=if(sum(abs(Weight[is.finite(Weight)]))>0)
    sum(abs(Weight[is.finite(Weight) & Weight>0]))/sum(abs(Weight[is.finite(Weight)])) else NA_real_,
  .groups="drop")
qc_top_weights <- valid_weights %>% filter(is.finite(Weight)) %>% group_by(View,Factor) %>%
  arrange(desc(Abs_Weight),Feature,.by_group=TRUE) %>% slice_head(n=20L) %>% ungroup()

# Match the independent PC scores and sample means to the selected MOFA scores.
pca_mofa <- bind_rows(lapply(names(qc_pcas),function(v) {
  z <- qc_pcas[[v]]; ids <- rownames(z$pca$x)
  stopifnot(all(ids %in% rownames(f_best)))
  fmat <- f_best[ids,,drop=FALSE]
  bind_rows(lapply(colnames(fmat),function(f) {
    data.frame(View=v,Factor=f,N_PC=sum(is.finite(fmat[,f]) & is.finite(z$pca$x[,1])),
               r_PC1=qc_cor(fmat[,f],z$pca$x[,1]),r_PC2=qc_cor(fmat[,f],z$pca$x[,2]),
               r_observed_mean=qc_cor(fmat[,f],z$mean))
  }))
}))

# miRNA PCA sensitivity: candidate reference controls and missing features.
# Both technical controls have already been excluded from training input.
mir <- data_list$miRNA
mir_specs <- list(All_features=list(exclude=character(),complete_features=FALSE),
                  Without_controls=list(exclude=controls,complete_features=FALSE),
                  Complete_features=list(exclude=character(),complete_features=TRUE),
                  Complete_without_controls=list(exclude=controls,complete_features=TRUE))
mir_sensitivity <- bind_rows(lapply(names(mir_specs),function(nm) {
  z <- do.call(qc_pca,c(list(mat=mir),mir_specs[[nm]])); w <- z$pca$rotation[,1]
  data.frame(Scenario=nm,N_features=z$p,N_hens=z$n,PC1_pct=z$variance[1],
             PC1_positive=sum(w>0),PC1_negative=sum(w<0),PC1_zero=sum(w==0))
}))
mir_reference <- qc_pcas$miRNA
mir_leave_one_out <- bind_rows(lapply(rownames(mir_reference$pca$x),function(id) {
  z <- qc_pca(mir[,colnames(mir)!=id,drop=FALSE]); features <- intersect(rownames(z$pca$rotation),rownames(mir_reference$pca$rotation))
  data.frame(Excluded_SampleID=id,PC1_pct=z$variance[1],N_features=z$p,
             Absolute_loading_r=abs(qc_cor(z$pca$rotation[features,1],mir_reference$pca$rotation[features,1])))
}))
mir_dominant <- var_df %>% filter(as.character(View)=="miRNA") %>% arrange(desc(Variance)) %>% slice_head(n=1)
mir_factor <- as.character(mir_dominant$Factor[1])
mir_summary <- data.frame(
  Metric=c("Dominant miRNA MOFA factor","MOFA variance explained within miRNA (%)","Independent miRNA PC1 variance (%)","PC1 without controls (%)","PC1 complete features (%)","PC1 complete without controls (%)","MOFA factor vs miRNA PC1 r","MOFA factor vs observed miRNA mean r","PC1 vs observed miRNA mean r","Minimum leave-one-hen-out PC1 (%)","Maximum leave-one-hen-out PC1 (%)","Minimum leave-one-hen-out absolute loading r","Remaining candidate normalization-control rows"),
  Value=as.character(c(mir_factor,mir_dominant$Variance[1],mir_reference$variance[1],mir_sensitivity$PC1_pct[2:4],
    pca_mofa$r_PC1[pca_mofa$View=="miRNA" & pca_mofa$Factor==mir_factor],
    pca_mofa$r_observed_mean[pca_mofa$View=="miRNA" & pca_mofa$Factor==mir_factor],
    qc_cor(mir_reference$pca$x[,1],mir_reference$mean),min(mir_leave_one_out$PC1_pct),max(mir_leave_one_out$PC1_pct),
    min(mir_leave_one_out$Absolute_loading_r,na.rm=TRUE),paste(controls,collapse="; "))))

# Recalculate the original nested tests and BH families within EVERY fitted seed,
# before applying the matching to the reference factors. Unmatched factors stay NA.
seed_tests <- bind_rows(lapply(seeds_to_test,function(seed) {
  z <- test_factor_scores(get_factors(trained_models[[as.character(seed)]])[[1]],metadata)$stats
  z$Seed <- paste0("Seed",seed)
  z
}))
match_ref <- data.frame(Seed=paste0("Seed",best_seed),Best_Factor=factor_names,Seed_Factor=factor_names,
                        Signed_Cor=1,Status="Reference model",stringsAsFactors=FALSE)
seed_matched <- bind_rows(match_ref,stability[,names(match_ref)]) %>%
  left_join(seed_tests,by=c("Seed","Seed_Factor"="Factor")) %>%
  mutate(Absolute_r=abs(Signed_Cor),Strong_match=is.finite(Absolute_r) & Absolute_r>=.90)
qc_robustness <- seed_matched %>% group_by(Best_Factor) %>% summarise(
  Seeds=n(),Matched=sum(is.finite(Absolute_r)),Strong_matches_including_reference=sum(Strong_match),
  Min_r_alternative=if(any(is.finite(Absolute_r) & Status!="Reference model")) min(Absolute_r[Status!="Reference model"],na.rm=TRUE) else NA_real_,
  Median_r_alternative=if(any(is.finite(Absolute_r) & Status!="Reference model")) median(Absolute_r[Status!="Reference model"],na.rm=TRUE) else NA_real_,
  Strain_testable=sum(is.finite(Strain_Adjusted_For_Week_FDR)),
  Strain_significant=sum(Strain_Adjusted_For_Week_FDR<.05,na.rm=TRUE),
  Week_testable=sum(is.finite(Categorical_Week_FDR)),Week_significant=sum(Categorical_Week_FDR<.05,na.rm=TRUE),
  Linear_age_significant=sum(Linear_Age_FDR<.05,na.rm=TRUE),
  Interaction_significant=sum(Categorical_Interaction_FDR<.05,na.rm=TRUE),
  Week_significant_strong_match=sum(Strong_match & Categorical_Week_FDR<.05,na.rm=TRUE),
  Strain_significant_strong_match=sum(Strong_match & Strain_Adjusted_For_Week_FDR<.05,na.rm=TRUE),.groups="drop")
qc_factor_summary <- factor_roles %>% left_join(qc_robustness,by=c("Factor"="Best_Factor"))

# S1 retains the original two-variable manuscript table, including ALL factors.
workbook("Table_S1_Factor_Associations.xlsx",bind_rows(
  factor_stats_df %>% transmute(Factor,Variable="Strain",`P-value`=Strain_Adjusted_For_Week_p,FDR=Strain_Adjusted_For_Week_FDR),
  factor_stats_df %>% transmute(Factor,Variable="Slaughter week",`P-value`=Categorical_Week_p,FDR=Categorical_Week_FDR)))

qc_notes <- data.frame(Item=c("Scope","Training","Selection","PCA","PCA signs","MOFA weights","Normalization controls","miRNA sensitivity","Seed matching","FDR","Interpretation","Further QC"),
  Explanation=c("Five views; all available factors are reported. Figure 3 prioritizes the selected strain factor.",
    "Five random seeds (1-5); unchanged model selection and training settings from the source repository.",
    "Smallest significant week-adjusted strain FDR, then three smallest significant strain-adjusted categorical-week FDRs excluding the strain factor. Other factors remain in Figure 2A-B.",
    "PCA centers already standardized features. Missing entire views are excluded, occasional missing entries mean-imputed only for diagnostic PCA. MOFA retains its original missing values.",
    "PC1 is oriented toward the observed mean standardized expression. Its overall sign is arbitrary.",
    "Signed weights are not LB/LSL mean differences or significance. Near-zero counts overlap the sign counts; they are descriptive only.",
    "Quail_18S and cel-miR-39-3p were removed from the supplied model input. The original RT-qPCR normalization is unchanged. Check reference stability and actual chip/batch assignments before interpreting global miRNA variation.",
    "All PCA scenarios use the 90-target input. With/without-control scenarios are identical because both controls were removed upstream; complete-feature and leave-one-animal-out PCA remain informative. These do not establish biological origin.",
    "Hungarian one-to-one matching; reference run included in significance counts. Strong match is an exploratory descriptive threshold |r| >= 0.90. Low-r matches should not be treated as recovered biological factors.",
    "Each association family is BH-adjusted across all factors separately within each fitted seed. Feature FDR is adjusted across all five views as in the original code.",
    "Computational agreement between PCA and MOFA supports a pattern in the supplied data; it does not establish biological causation or exclude technical effects.",
    "Original unnormalized qPCR data, normalization reference stability, chip/batch assignments and treatment metadata are required to assess technical and biological origins."))
qc_sheets <- list(Guide=qc_notes,Input_QC=input_qc,Factor_summary=qc_factor_summary,
  miRNA_summary=mir_summary,PCA_summary=pca_summary,miRNA_sensitivity=mir_sensitivity,
  miRNA_leave_one_out=mir_leave_one_out,Seed_matched_tests=seed_matched,
  Model_selection=diagnostics_df,Variance_explained=var_df,MOFA_signed_weights=weight_signs,
  MOFA_vs_PCA=pca_mofa,PCA_loadings=pca_loadings,PCA_scores=pca_scores,
  Top20_weights=qc_top_weights,Feature_ID_matching=weight_qc_df,
  Session_information=data.frame(Text=capture.output(sessionInfo())))
qc_wb <- openxlsx::createWorkbook()
qc_header <- openxlsx::createStyle(fgFill="#E8EDF2",fontColour="#18344B",textDecoration="bold",border="bottom")
for(nm in names(qc_sheets)) {
  openxlsx::addWorksheet(qc_wb,nm)
  dd <- as.data.frame(qc_sheets[[nm]])
  openxlsx::writeData(qc_wb,nm,dd,withFilter=nrow(dd)>0L,keepNA=TRUE,na.string="NA",headerStyle=qc_header)
  openxlsx::freezePane(qc_wb,nm,firstRow=TRUE)
  openxlsx::setColWidths(qc_wb,nm,cols=seq_len(ncol(dd)),widths=20)
}
openxlsx::setColWidths(qc_wb,"Guide",cols=2,widths=110)
openxlsx::addStyle(qc_wb,"Guide",style=openxlsx::createStyle(wrapText=TRUE, valign="top"),rows=seq_len(nrow(qc_notes))+1L,cols=2,gridExpand=TRUE)
openxlsx::setRowHeights(qc_wb,"Guide",rows=seq_len(nrow(qc_notes))+1L,heights=45)
openxlsx::setColWidths(qc_wb,"miRNA_summary",cols=1,widths=58)
openxlsx::setColWidths(qc_wb,"miRNA_summary",cols=2,widths=42)
openxlsx::saveWorkbook(qc_wb,file.path(main_dir,"02_Main_Tables","Model_Diagnostics.xlsx"),overwrite=TRUE)
message("QC workbook saved: ",file.path(main_dir,"02_Main_Tables","Model_Diagnostics.xlsx"))


