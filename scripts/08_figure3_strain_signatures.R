# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 08 | Figure 3 and Table S2: strain-associated molecular signatures
#
# Select up to 15 significant strain factor features per view by absolute weight. Color
# bars by observed LB versus LSL means, not by weight sign. Export the
# selected features and descriptive sample-level plots; optional annotations
# do not determine eligibility.
# ==============================================================================

# The FDR is for the feature-level LB/LSL contrast adjusted for categorical week.
# Weights describe MOFA contributions, NOT the direction of group mean differences.
# Direction ("Higher in") is calculated from observed input Z-score means.
# Select up to 15 significant features per view by absolute weight.
# Feature validation PDFs are retained under Supplementary Figures.
message("\nGenerating Figure 3: significant features and strain validation...")
validation_dir <- file.path(supp_fig, "Feature_Validation")
dir.create(validation_dir, recursive=TRUE, showWarnings=FALSE)
view_label3 <- c(Femur_mRNA="Femoral mRNA", 
                 jejunum_mRNA="Jejunum mRNA", miRNA="Jejunal miRNA",
                 Microbiome="Duodenal microbiota", Blood_Biomarkers="Plasma biomarkers")
fmt_fdr3 <- function(x) ifelse(!is.finite(x),"NA",
                               ifelse(x<0.001,formatC(x,format="e",digits=1),
                                      sprintf("%.3f",x)))

# Retain finite strain factor weights (including zero), named features and significant
# strain effects after categorical-week adjustment. Rank by absolute weight;
# display at most 15 features per molecular view.
strain_candidates <- valid_weights %>%
  filter(Factor==strain_factor, is.finite(Weight), !is.na(Feature),
         !(View=="miRNA" & Feature %in% controls),
         !(View %in% c("Femur_mRNA","jejunum_mRNA") & grepl("^ENSGALG",Feature,ignore.case=TRUE))) %>%
  left_join(discovery_df %>%
              select(View,Feature,Strain_Adjusted_For_Week_FDR,
                     Strain_Adjusted_For_Week_p,N),by=c("View","Feature")) %>%
  filter(is.finite(Strain_Adjusted_For_Week_FDR),
         Strain_Adjusted_For_Week_FDR < 0.05) %>%
  distinct(View,Feature,.keep_all=TRUE)

# Observed mean of each feature in each strain; no assumption about weight sign.
get_strain_means3 <- function(v,feat) {
  mm <- data_list[[v]]
  if(is.null(mm)) return(c(LB=NA_real_,LSL=NA_real_,N_LB=0,N_LSL=0))
  k <- match(feat,rownames(mm))
  if(is.na(k)) return(c(LB=NA_real_,LSL=NA_real_,N_LB=0,N_LSL=0))
  x <- as.numeric(mm[k,])
  strain <- as.character(metadata$Strain[match(colnames(mm),metadata$SampleID)])
  c(LB=if(any(is.finite(x) & strain=="LB")) mean(x[strain=="LB"],na.rm=TRUE) else NA_real_,
    LSL=if(any(is.finite(x) & strain=="LSL")) mean(x[strain=="LSL"],na.rm=TRUE) else NA_real_,
    N_LB=sum(is.finite(x) & strain=="LB"), N_LSL=sum(is.finite(x) & strain=="LSL"))
}
if(nrow(strain_candidates)>0) {
  group_means3 <- t(vapply(seq_len(nrow(strain_candidates)),function(i) {
    get_strain_means3(as.character(strain_candidates$View[i]),
                      as.character(strain_candidates$Feature[i]))
  },numeric(4)))
  strain_candidates$Mean_LB <- group_means3[,"LB"]
  strain_candidates$Mean_LSL <- group_means3[,"LSL"]
  strain_candidates$N_LB <- group_means3[,"N_LB"]
  strain_candidates$N_LSL <- group_means3[,"N_LSL"]
  stopifnot(all(strain_candidates$N_LB+strain_candidates$N_LSL==strain_candidates$N))
  strain_candidates <- strain_candidates %>%
    mutate(Higher_in=case_when(
      is.na(Mean_LB)|is.na(Mean_LSL)~"Unknown",
      Mean_LSL>Mean_LB~"LSL",
      Mean_LB>Mean_LSL~"LB",
      TRUE~"Equal"),
      Mean_Difference_LSL_minus_LB=Mean_LSL-Mean_LB,
      FDR_Label=fdr_stars(Strain_Adjusted_For_Week_FDR),
      Feature_Clean=as.character(Feature),
      View_Clean=ifelse(View %in% names(view_label3),
                        unname(view_label3[View]),View))
}
# Keep an empty, correctly typed table if no feature passes the FDR threshold.
if(nrow(strain_candidates)==0) {
  strain_candidates$Mean_LB <- numeric(0)
  strain_candidates$Mean_LSL <- numeric(0)
  strain_candidates$N_LB <- numeric(0)
  strain_candidates$N_LSL <- numeric(0)
  strain_candidates$Higher_in <- character(0)
  strain_candidates$Mean_Difference_LSL_minus_LB <- numeric(0)
  strain_candidates$FDR_Label <- character(0)
  strain_candidates$Feature_Clean <- character(0)
  strain_candidates$View_Clean <- character(0)
}
intermediate_csv(strain_candidates,file.path(table_dir,"Fig3_All_Significant_Strain_Features.csv"),
                 row.names=FALSE)
# Rank first; annotation never determines eligibility or rank.
mrna_views3 <- c("Femur_mRNA",  "jejunum_mRNA")
strain_candidates <- strain_candidates %>%
  group_by(View) %>% arrange(desc(Abs_Weight), Feature, .by_group=TRUE) %>%
  mutate(Rank=row_number()) %>% ungroup()
sig_strain <- strain_candidates %>% filter(Rank <= 15L)
stopifnot(!anyDuplicated(sig_strain[c("View","Feature")]),
          all(sig_strain$Strain_Adjusted_For_Week_FDR < .05),
          all(table(sig_strain$View) <= 15L))
# Optional, independently sourced annotation table. Missing annotations are
# retained as NA; the figure always remains in absolute-weight rank order.
annotation_path3 <- Sys.getenv("MOFA_STRAIN_ANNOTATIONS", unset="annotations/Figure3_annotations.csv")
sig_strain$Function <- rep(NA_character_, nrow(sig_strain))
sig_strain$Annotation_source <- rep(NA_character_, nrow(sig_strain))
if(file.exists(annotation_path3)) {
  ann3 <- read.csv(annotation_path3, stringsAsFactors=FALSE, na.strings=c("", "NA"))
  stopifnot(all(c("View","Feature","Function","Annotation_source") %in% names(ann3)),
            !anyDuplicated(ann3[c("View","Feature")]))
  sig_strain <- sig_strain %>% select(-Function,-Annotation_source) %>%
    left_join(ann3[,c("View","Feature","Function","Annotation_source")],by=c("View","Feature"))
}
utils::write.csv(strain_candidates,file.path(table_dir,"Figure3_All_Eligible_Ranked.csv"),row.names=FALSE)
utils::write.csv(sig_strain,file.path(table_dir,"Figure3_Selected_Features.csv"),row.names=FALSE)
make_f3 <- function(v,letter) {
  d <- sig_strain %>% filter(View==v) %>% arrange(Rank)
  if(!nrow(d)) return(ggplot()+theme_void()+labs(title=paste(letter,view_label3[v]),subtitle="No eligible features"))
  grouped <- v %in% mrna_views3 # italicize gene labels only
  d$pos <- seq_len(nrow(d))
  lim <- max(max(abs(d$Weight))*1.28, 1e-6)
  label3 <- gsub("_"," ",d$Feature,fixed=TRUE)
  if(v=="miRNA") label3 <- gsub("_","-",d$Feature,fixed=TRUE)
  # Retain exact assay IDs when cleaned labels would collide.
  colliding <- duplicated(label3) | duplicated(label3,fromLast=TRUE)
  label3[colliding] <- d$Feature[colliding]
  d$Panel <- paste(letter,view_label3[v])
  p <- ggplot(d,aes(Weight,pos,fill=Higher_in))+
    geom_vline(xintercept=0,colour="grey70",linewidth=.35)+
    geom_col(orientation="y",width=.65)+
    geom_text(aes(label=FDR_Label,hjust=ifelse(Weight>=0,-.15,1.15)),size=3)+
    scale_fill_manual(values=c(strain_colors,Equal="grey60",Unknown="grey60"),limits=c("LB","LSL","Equal","Unknown"),breaks=c("LB","LSL"),drop=FALSE,na.value="grey60",name="Higher observed mean in")+
    scale_x_continuous(limits=c(-lim,lim),expand=expansion(mult=0))+
    scale_y_reverse(breaks=d$pos,labels=label3,limits=c(max(d$pos)+.65,.2),expand=expansion(mult=0))+
    facet_wrap(~Panel,ncol=1)+
    labs(x=paste("Signed",short_factor(strain_factor),"weight"),y=NULL)+theme_classic(base_size=12)+
    theme(strip.background=element_rect(fill=view_colors[v],colour=NA),
          strip.text=element_text(face="bold",colour=if(v %in% c("miRNA","Blood_Biomarkers")) "white" else "#222222",size=13,margin=margin(7,4,7,4)),axis.text.y=element_text(face=if(grouped) "italic" else "plain",colour="grey15",size=10),axis.ticks.y=element_blank(),axis.line.y=element_blank(),legend.position="bottom",plot.margin=margin(10,12,8,10))
  p
}
fig3_order <- c("Femur_mRNA","jejunum_mRNA","miRNA","Microbiome","Blood_Biomarkers")
fig3_panels <- Map(make_f3,fig3_order,paste0(letters[seq_along(fig3_order)],"."))
p_fig3 <- wrap_plots(fig3_panels, design="AABBCC\n#DDEE#", heights=c(15,9), guides="collect") & theme(legend.position="bottom")
ggsave(file.path(plot_dir,"Figure_3.pdf"),p_fig3,width=18,height=12,device=cairo_pdf)
# Individual bird-level boxplots for ONLY the Figure 3 selected significant
# features; one PDF per view, under Supplementary Figures.
validation_rows3 <- list()
for(v in names(data_list)) {
  sel <- sig_strain %>% filter(View==v)
  if(nrow(sel)==0) next
  mm <- data_list[[v]]
  rows <- lapply(seq_len(nrow(sel)),function(i) {
    feat <- as.character(sel$Feature[i])
    k <- match(feat,rownames(mm))
    if(is.na(k)) return(NULL)
    data.frame(SampleID=colnames(mm),Feature=feat,
               Value=as.numeric(mm[k,]),View=v,
               Higher_in=sel$Higher_in[i],
               FDR=sel$Strain_Adjusted_For_Week_FDR[i],
               Weight=sel$Weight[i])
  })
  dd <- bind_rows(rows) %>%
    left_join(metadata %>% select(SampleID,Strain,Timepoint),by="SampleID") %>%
    filter(is.finite(Value),!is.na(Strain)) %>%
    mutate(Panel=paste0(Feature,"\nHigher: ",Higher_in,
                        " | ",fdr_stars(FDR)))
  if(nrow(dd)==0) next
  validation_rows3[[v]] <- dd
  ncols <- min(5L,nrow(sel))
  nrows <- ceiling(nrow(sel)/ncols)
  pv <- ggplot(dd,aes(Strain,Value,color=Strain,fill=Strain))+
    geom_boxplot(width=.5,alpha=.23,outlier.shape=NA)+
    geom_jitter(width=.14,height=0,alpha=.5,size=.75)+
    facet_wrap(~Panel,ncol=ncols,scales="free_y")+
    scale_color_manual(values=strain_colors)+
    scale_fill_manual(values=strain_colors)+
    labs(title=paste(strain_factor,"strain validation:",unname(view_label3[v])),
         subtitle="Observed feature Z-scores; only BH-FDR-significant features",
         x="Strain",y="Observed input feature Z-score")+
    theme_classic(base_size=11)+
    theme(legend.position="none",strip.text=element_text(face="bold",size=9))
  ggsave(file.path(validation_dir, paste0("Figure3_Validation_", v, ".pdf")),
         pv, width=max(7, 3*ncols), height=max(4, 2.8*nrows+1),
         device=grDevices::cairo_pdf)
}
if(length(validation_rows3)>0) {
  utils::write.csv(bind_rows(validation_rows3),
                   file.path(main_tab,"Figure3_Validation_Individual_Observations.csv"),
                   row.names=FALSE)
}
# Table S2 | Selected strain-associated features (Figure 3)
figure3_table <- sig_strain %>% transmute(
  Feature, `Molecular view`=View_Clean, Factor, `Signed MOFA weight`=Weight,
  `Mean LB`=Mean_LB, `Mean LSL`=Mean_LSL,
  `Strain P-value`=Strain_Adjusted_For_Week_p, `Strain FDR`=Strain_Adjusted_For_Week_FDR)
stopifnot(nrow(figure3_table) == nrow(sig_strain),
          all(figure3_table$`Strain FDR` < .05),
          !anyDuplicated(figure3_table[c("Molecular view", "Feature")]))
workbook("Table_S2_Strain_Molecular_Features.xlsx", figure3_table)


