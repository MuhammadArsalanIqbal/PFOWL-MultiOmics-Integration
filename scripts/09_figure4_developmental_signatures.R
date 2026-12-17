# Curated panels depend on the previously reviewed factor identities.
# Stop only after new overview, Figure 3 and QC have been exported.
if (!identical(strain_factor,"Factor2") || !setequal(time_factors,c("Factor3","Factor4","Factor6")) || length(factor_names)!=8L)
  stop("Factor roles/count changed after control exclusion. Review Factor_Selection.csv and Model_Diagnostics.xlsx before assigning curated Figures 4-7.")

# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 09 | Figure 4 and Table S3: developmental molecular signatures
#
# Summarize F3, F4 and F6 using up to 30 highest-absolute-weight features per
# view. Use observed weighted Z-scores, retain signatures with at least half
# the features and at least two observed values, and test continuous age,
# categorical week and interactions. Plot nine selected age-associated
# features.
# ==============================================================================

# Three columns = Factors 3, 4, 6.
# Top: five omics-view linear slope forest plots per factor.
# Bottom: three representative feature trajectories per factor, split by strain.
# Inputs are ALREADY feature-wise Z-scored: NO second scaling of omics data.
# A signature is a weighted summary, NOT an independent validation of MOFA2.
message("Calculating developmental signatures...")
FOCUS_F4 <- time_factors
if(length(FOCUS_F4)!=3) stop("Expected three prioritized developmental factors")

# Helper: summarize sample-level values by strain/week with t-based 95% CI.
mean_ci <- function(d, value_col) {
  d %>% group_by(Strain,Timepoint) %>%
    summarise(n=sum(is.finite(.data[[value_col]])),
              Mean=mean(.data[[value_col]],na.rm=TRUE),
              SD=sd(.data[[value_col]],na.rm=TRUE),.groups="drop") %>%
    mutate(SE=SD/sqrt(n), tcrit=ifelse(n>1,qt(.975,n-1),NA_real_),
           Low=Mean-tcrit*SE,High=Mean+tcrit*SE)
}

# A. Construct a weighted signature for each factor and molecular view.
# Weighted sum divided by sum of absolute observed weights.
signature_rows <- list(); signature_tests <- list(); signature_members <- list()
for (f in FOCUS_F4) for (v in names(data_list)) {
  ww <- valid_weights %>% filter(Factor==f,View==v, is.finite(Weight), !(View=="miRNA" & Feature %in% controls)) %>%
    arrange(desc(Abs_Weight)) %>% slice_head(n=30)
  if(nrow(ww)<2) next
  signature_members[[paste(f,v)]] <- ww
  mm <- data_list[[v]][match(ww$Feature,rownames(data_list[[v]])),,drop=FALSE]
  stopifnot(all(rownames(mm)==ww$Feature))
  numerator <- colSums(sweep(mm,1,ww$Weight,`*`),na.rm=TRUE)
  denominator <- colSums(sweep(is.finite(mm),1,abs(ww$Weight),`*`))
  signature <- numerator/denominator
  signature[denominator==0 | colSums(is.finite(mm))<max(2,ceiling(nrow(mm)/2))] <- NA_real_
  dd <- data.frame(SampleID=colnames(mm),Signature=signature) %>%
    left_join(metadata %>% select(SampleID,Strain,Timepoint,Timepoint_factor,Timepoint_c),by="SampleID") %>%
    mutate(Factor=f,View=v)
  signature_rows[[paste(f,v)]] <- dd
  good <- dd %>% filter(is.finite(Signature),!is.na(Strain),!is.na(Timepoint_factor))
  p_week <- NA_real_; p_interaction <- NA_real_; slope <- NA_real_; lo <- NA_real_; hi <- NA_real_
  if(nrow(good)>=15 && n_distinct(good$Timepoint)>=3 && sd(good$Signature)>0) {
    # Categorical week effect adjusted for strain; linear slope reported separately.
    reduced <- lm(Signature~Strain,data=good)
    additive <- lm(Signature~Strain+Timepoint_factor,data=good)
    interaction <- lm(Signature~Strain*Timepoint_factor,data=good)
    linear <- lm(Signature~Strain+Timepoint_c,data=good)
    p_week <- tryCatch(anova(reduced,additive)$`Pr(>F)`[2],error=function(e)NA_real_)
    p_interaction <- tryCatch(anova(additive,interaction)$`Pr(>F)`[2],error=function(e)NA_real_)
    if("Timepoint_c" %in% names(coef(linear))) {
      slope <- unname(coef(linear)["Timepoint_c"])
      ci <- tryCatch(confint(linear,"Timepoint_c"),error=function(e)c(NA_real_,NA_real_))
      lo <- ci[1];hi <- ci[2]
    }
  }
  signature_tests[[paste(f,v)]] <- data.frame(Factor=f,View=v,N=nrow(good),
                                              Week_p=p_week,Interaction_p=p_interaction,Linear_Slope=slope,
                                              Linear_Slope_CI_Low=lo,Linear_Slope_CI_High=hi)
}
fig4_signature_data <- bind_rows(signature_rows)
fig4_signature_tests <- bind_rows(signature_tests) %>%
  mutate(Week_FDR=p.adjust(Week_p,"BH"),Interaction_FDR=p.adjust(Interaction_p,"BH"))
intermediate_csv(fig4_signature_data,file.path(table_dir,"Fig4_FiveView_Sample_Signatures.csv"),row.names=FALSE)
intermediate_csv(fig4_signature_tests,file.path(table_dir,"Fig4_FiveView_Week_Statistics.csv"),row.names=FALSE)

# B. Forest plots: one row per omics view, five views for each factor.
# Linear slope: lm(signature ~ Strain + Timepoint_c).
# BH-FDR for 15 factor-by-view linear slope tests, distinct from categorical-week FDR.
fig4_signature_tests$Linear_p <- vapply(seq_len(nrow(fig4_signature_tests)), function(i) {
  z <- fig4_signature_tests[i, ]
  d <- fig4_signature_data %>%
    filter(Factor == z$Factor, View == z$View, is.finite(Signature),
           !is.na(Strain), is.finite(Timepoint_c))
  if (nrow(d) < 15 || n_distinct(d$Timepoint) < 3 ||
      length(unique(d$Strain)) < 2 || sd(d$Signature) == 0) return(NA_real_)
  fit <- tryCatch(lm(Signature ~ Strain + Timepoint_c, data=d), error=function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  co <- summary(fit)$coefficients
  if (!"Timepoint_c" %in% rownames(co)) return(NA_real_)
  unname(co["Timepoint_c","Pr(>|t|)"])
}, numeric(1))
fig4_signature_tests$Linear_FDR <- p.adjust(fig4_signature_tests$Linear_p,
                                            method="BH", n=length(FOCUS_F4)*length(data_list))
intermediate_csv(fig4_signature_tests,
                 file.path(table_dir,"Fig4_FiveView_Week_Statistics.csv"),row.names=FALSE)

VIEW_F4 <- c("Femur_mRNA","jejunum_mRNA",
             "miRNA","Microbiome","Blood_Biomarkers")
VIEW_F4 <- c(VIEW_F4, setdiff(names(data_list),VIEW_F4))
VIEW_F4 <- intersect(VIEW_F4,names(data_list))
VIEW_LABEL_F4 <- c(Femur_mRNA="Femoral mRNA",
                   jejunum_mRNA="Jejunal mRNA",miRNA="Jejunal miRNA",
                   Microbiome="Duodenal microbiota",Blood_Biomarkers="Plasma biomarkers")



figure4_candidates <- valid_weights %>% filter(Factor %in% time_factors, is.finite(Weight), !(View=="miRNA" & Feature %in% controls), !grepl("^ENSGALG",Feature,ignore.case=TRUE)) %>% left_join(discovery_df,by=c("View","Feature")) %>% filter(is.finite(Categorical_Week_FDR),Categorical_Week_FDR<.05) %>% group_by(Factor,View) %>% arrange(desc(Abs_Weight),.by_group=TRUE) %>% mutate(Weight_rank=row_number()) %>% ungroup()
write.csv(figure4_candidates,file.path(main_tab,"Figure4_Eligible_Candidates.csv"),row.names=FALSE)

format_f4_fdr <- function(x) {
  ifelse(is.na(x),"NA",ifelse(x<0.001,formatC(x,format="e",digits=1),
                              sprintf("%.3f",x)))
}
factor_header_f4 <- c(Factor3="a. F3",
                      Factor4="b. F4",
                      Factor6="c. F6")
factor_tint_f4 <- c(Factor3="#D9E9FC",Factor4="#EBDDFA",Factor6="#DDEFD8")

make_f4_forest <- function(f) {
  d <- fig4_signature_tests %>%
    filter(Factor==f, View %in% VIEW_F4) %>%
    mutate(View=factor(View,levels=rev(VIEW_F4)),
           View_label=unname(VIEW_LABEL_F4[as.character(View)]),
           Significant=!is.na(Linear_FDR) & Linear_FDR<0.05,
           FDR_label=fdr_stars(Linear_FDR))
  # Keep non-estimable views in the output as NA; never invent an estimate.
  d$View_label[is.na(d$View_label)] <- as.character(d$View)[is.na(d$View_label)]
  intermediate_csv(d,file.path(table_dir,paste0("Fig4_Forest_",f,".csv")),row.names=FALSE)
  good <- d %>% filter(is.finite(Linear_Slope),
                       is.finite(Linear_Slope_CI_Low),
                       is.finite(Linear_Slope_CI_High))
  if(nrow(good)==0) return(ggplot()+theme_void()+labs(title=paste(f,"No estimable slopes")))
  x_min <- min(c(good$Linear_Slope_CI_Low,0),na.rm=TRUE)
  x_max <- max(c(good$Linear_Slope_CI_High,0),na.rm=TRUE)
  span <- max(x_max-x_min,0.1)
  fdr_x <- x_max + 0.20*span
  right_lim <- x_max + 0.65*span
  # Omics-view identity is shown by color. Solid point = BH-FDR < 0.05;
  # open point = not significant. Never remove non-significant views.
  ggplot(d,aes(x=Linear_Slope,y=View,color=as.character(View)))+
    geom_vline(xintercept=0,linetype="dashed",color="grey40")+
    geom_segment(aes(x=Linear_Slope_CI_Low,xend=Linear_Slope_CI_High,
                     yend=View),linewidth=.85,na.rm=TRUE)+
    geom_point(aes(shape=Significant),size=2.8,stroke=1.1,na.rm=TRUE)+
    geom_text(aes(x=fdr_x,label=FDR_label),hjust=0,size=3,
              color="black",show.legend=FALSE)+
    annotate("text",x=fdr_x,y=length(VIEW_F4)+.55,
             label="BH-FDR",hjust=0,fontface="bold",size=3.2)+
    scale_color_manual(values=view_colors,drop=FALSE,guide="none")+
    scale_shape_manual(values=c("TRUE"=16,"FALSE"=1),guide="none")+
    scale_y_discrete(labels=function(x) unname(ifelse(x %in% names(VIEW_LABEL_F4),
                                                      VIEW_LABEL_F4[x],x)))+
    coord_cartesian(xlim=c(x_min-.10*span,right_lim),clip="off")+
    labs(title=factor_header_f4[[f]],
         subtitle="Omics-colored effect per week (95% CI; solid = BH-FDR < 0.05)",
         x="Effect per week",y="Omics view")+
    theme_classic(base_size=11)+
    theme(plot.title=element_text(face="bold",size=12),
          plot.subtitle=element_text(size=8.4),
          axis.text.y=element_text(size=9),
          plot.margin=margin(8,10,8,8))
}

# C. Representative age-associated features selected for manuscript display.
# These nine named features were chosen for display and are checked against
# finite weights and categorical-week FDR < 0.05; no enrichment test is performed.
fig4_plan <- data.frame(Factor=rep(FOCUS_F4,each=3),Slot=rep(1:3,3),
                        View=c("Femur_mRNA","miRNA","jejunum_mRNA",
                               "Femur_mRNA","jejunum_mRNA","Microbiome",
                               "Microbiome","jejunum_mRNA","miRNA"),
                        Feature=c("SLC37A2","miR-122-5p","CALB1","ADAMTS2","APOA1","ligilactobacillus",
                                  "romboutsia","PAPSS2","miR-215-5p"))
fig4_features <- fig4_plan %>% left_join(valid_weights,by=c("Factor","View","Feature")) %>%
  left_join(discovery_df,by=c("View","Feature")) %>%
  mutate(Display_FDR=Categorical_Week_FDR,Selection_Test="Slaughter-week")
utils::write.csv(fig4_features,file.path(table_dir,"Figure4_Planned_Features_Check.csv"),row.names=FALSE)
if(nrow(fig4_features)!=9L || any(!is.finite(fig4_features$Weight)) ||
   any(!is.finite(fig4_features$Display_FDR) | fig4_features$Display_FDR>=.05))
  stop("Figure 4 planned features failed identity or age-FDR checks; review model and inputs.")
utils::write.csv(fig4_features,file.path(table_dir,"Figure4_Selected_Features.csv"),row.names=FALSE)

make_f4_features <- function(f) {
  sel <- fig4_features %>% filter(Factor==f)
  if(nrow(sel)==0) return(ggplot()+theme_void()+labs(title="No matched features"))
  rows <- lapply(seq_len(nrow(sel)),function(i) {
    v <- as.character(sel$View[i]); feat <- as.character(sel$Feature[i])
    k <- match(feat,rownames(data_list[[v]]))
    if(is.na(k)) return(NULL)
    data.frame(SampleID=colnames(data_list[[v]]),
               Expression=as.numeric(data_list[[v]][k,]),
               Feature=feat,View=v,Factor=f,
               FDR=sel$Display_FDR[i], FDR_Type=sel$Selection_Test[i])
  })
  d <- bind_rows(rows) %>%
    left_join(metadata %>% select(SampleID,Strain,Timepoint),by="SampleID") %>%
    filter(is.finite(Expression),!is.na(Timepoint),!is.na(Strain)) %>%
    # Each label identifies the ORIGINAL test supporting that representative:
    # categorical slaughter week or strain adjusted for categorical week.
    mutate(Panel=paste0(Feature," (",gsub("_"," ",View),")\n",
                        FDR_Type, " BH-FDR = ", format_f4_fdr(FDR)))
  # Respect the requested top/middle/bottom slot order in facets.
  ordered_panels <- d %>% distinct(View,Feature,Panel) %>%
    left_join(sel %>% select(View,Feature,Slot),by=c("View","Feature")) %>%
    arrange(Slot) %>% pull(Panel)
  d$Panel <- factor(d$Panel,levels=unique(ordered_panels))
  intermediate_csv(d,file.path(table_dir,paste0("Fig4_Feature_Points_",f,".csv")),
                   row.names=FALSE)
  if(nrow(d)==0) return(ggplot()+theme_void()+labs(title="No feature observations"))
  summ <- d %>% group_by(Panel,Strain,Timepoint) %>%
    summarise(n=n(),Mean=mean(Expression),SD=sd(Expression),.groups="drop") %>%
    mutate(SE=SD/sqrt(n),
           tcrit=ifelse(n>1,qt(.975,n-1),NA_real_),
           Low=Mean-tcrit*SE,High=Mean+tcrit*SE)
  intermediate_csv(summ,file.path(table_dir,paste0("Fig4_Feature_Means_",f,".csv")),
                   row.names=FALSE)
  # Each existing developmental week is its own category: no pooling of weeks.
  # n is the number of observed birds for this feature, strain and week.
  intermediate_csv(summ %>% select(Panel,Strain,Timepoint,n),
                   file.path(table_dir,paste0("Fig4_Birds_Per_Week_",f,".csv")),
                   row.names=FALSE)
  # Facet label gives feature/FDR; an omics-colored tag gives the molecular layer.
  # Strain colors remain red (LB) and green (LSL) in every panel.
  layer_tags <- d %>% distinct(Panel,View) %>%
    mutate(View_Label=unname(VIEW_LABEL_F4[View]),
           View_Label=ifelse(is.na(View_Label),View,View_Label))
  ggplot()+
    geom_point(data=d,aes(x=Timepoint,y=Expression,color=Strain),
               position=position_jitter(width=.09,height=0,seed=42),
               alpha=.12,size=.45,show.legend=FALSE)+
    geom_ribbon(data=summ %>% filter(Strain=="LB"),
                aes(Timepoint,ymin=Low,ymax=High,group=Strain),
                fill=strain_colors[["LB"]],alpha=.17,na.rm=TRUE)+
    geom_ribbon(data=summ %>% filter(Strain=="LSL"),
                aes(Timepoint,ymin=Low,ymax=High,group=Strain),
                fill=strain_colors[["LSL"]],alpha=.17,na.rm=TRUE)+
    geom_line(data=summ,aes(Timepoint,Mean,color=Strain,group=Strain),linewidth=.85)+
    geom_point(data=summ,aes(Timepoint,Mean,color=Strain),size=1.7)+
    geom_label(data=layer_tags,aes(x=-Inf,y=Inf,label=View_Label,fill=View),
               inherit.aes=FALSE,hjust=-.08,vjust=1.05,size=2.7,
               label.size=0,color="white",fontface="bold")+
    facet_wrap(~Panel,ncol=1,scales="free_y")+
    scale_color_manual(values=strain_colors)+
    scale_fill_manual(values=view_colors,guide="none")+
    scale_x_continuous(breaks=c(16,17,18,20,21,22,23))+
    labs(title=paste0(c(Factor3="d", Factor4="e", Factor6="f")[[f]], ". ", sub("Factor", "F", f)),
         x="Slaughter week",y="Feature Z-score")+
    theme_classic(base_size=10)+
    theme(strip.background=element_rect(fill=factor_tint_f4[[f]],color=NA),
          strip.text=element_text(face="bold",size=9),
          plot.title=element_text(face="bold",size=10),
          legend.position="bottom")
}

# Assemble signature-effect forest plots above representative feature profiles.
p4_top <- lapply(FOCUS_F4,make_f4_forest)
p4_bottom <- lapply(FOCUS_F4,make_f4_features)
fig4_final <- (p4_top[[1]] | p4_top[[2]] | p4_top[[3]]) /
  (p4_bottom[[1]] | p4_bottom[[2]] | p4_bottom[[3]]) +
  plot_layout(heights=c(0.85,1.8),guides="collect")+
  plot_annotation(
    title="Figure 4. Feature-Level Temporal Dynamics Across Slaughter Weeks for Factors 3, 4 and 6",
    subtitle=paste("Top: strain-adjusted signature slopes (95% CI); BH-FDR significance: ***, **, *, ns.",
                   "Bottom: factor-distinctive molecular features, colored omics tags,",
                   "LB/LSL trajectories (mean and 95% CI); selected features pass strain-adjusted week BH-FDR < 0.05."),
    theme=theme(plot.title=element_text(face="bold",size=17)))
ggsave(file.path(plot_dir,"Figure_4.pdf"),fig4_final,
       width=17,height=13,device=cairo_pdf)

# Table S3 | Signature members and nine representative features (Figure 4)
# Include each factor/view/feature combination once, even if it is in both sets.
figure4_members <- bind_rows(bind_rows(signature_members),
                             fig4_features %>% select(Factor, View, Feature, Weight)) %>%
  distinct(Factor, View, Feature, .keep_all=TRUE)
figure4_table <- figure4_members %>%
  select(Factor, View, Feature, Weight) %>%
  left_join(discovery_df, by=c("View", "Feature")) %>%
  transmute(Feature, `Molecular view`=unname(VIEW_LABEL_F4[View]), Factor,
            `Signed MOFA weight`=Weight, `Linear effect per week`=Timepoint_Slope,
            `95% CI lower`=Timepoint_CI_Lower, `95% CI upper`=Timepoint_CI_Upper,
            `Linear age P-value`=Timepoint_p, `Linear age FDR`=Timepoint_FDR,
            `Slaughter-week P-value`=Categorical_Week_p, `Slaughter-week FDR`=Categorical_Week_FDR)
stopifnot(!anyDuplicated(figure4_table[c("Factor", "Molecular view", "Feature")]))
workbook("Table_S3_Developmental_Molecular_Features.xlsx", figure4_table)
table_s4 <- fig4_signature_tests %>%
  transmute(
    Factor = sub("^Factor", "F", as.character(Factor)),
    `Molecular view` = unname(VIEW_LABEL_F4[as.character(View)]),
    N,
    `Linear effect per week` = Linear_Slope,
    `95% CI lower` = Linear_Slope_CI_Low,
    `95% CI upper` = Linear_Slope_CI_High,
    `Linear age P-value` = Linear_p,
    `Linear age FDR` = Linear_FDR,
    `Slaughter-week P-value` = Week_p,
    `Slaughter-week FDR` = Week_FDR,
    `Week-by-strain interaction P-value` = Interaction_p,
    `Week-by-strain interaction FDR` = Interaction_FDR
  )
stopifnot(nrow(table_s4) == length(time_factors)*length(data_list),
          !anyNA(table_s4$`Molecular view`),
          !anyDuplicated(table_s4[c("Factor", "Molecular view")]))
workbook("Table_S4_Developmental_Signature_Associations.xlsx", table_s4)
