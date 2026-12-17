# ==============================================================================
# P-FOWL | Six manuscript tables, original supplied Excel format
# Every number is computed during this run. The reference workbooks provided
# the layout only: their old values are not copied into these workbooks.
# ==============================================================================
source(file.path(repo_root,"scripts","table_layout.R"),local=environment(),encoding="UTF-8")
# S5: retain exactly the two planned FDR families of the original manuscript.
pooled_s5 <- pooled_all_factors %>% transmute(Factor,Phenotype,Analysis="Pooled Spearman",
  N=n,Estimate=rho,`P-value`=p_value,FDR)
adjusted_s5 <- adj_df %>% transmute(Factor,Phenotype,Analysis="Adjusted standardized beta",
  N,Estimate=Beta_Std,`P-value`=p_value,FDR)
stopifnot(nrow(pooled_s5)==56L,nrow(adjusted_s5)==14L)
table_s5 <- bind_rows(pooled_s5,adjusted_s5) %>%
  mutate(Factor=factor(Factor,levels=factor_names),Phenotype=factor(Phenotype,levels=pheno_cols),
         Analysis=factor(Analysis,levels=c("Pooled Spearman","Adjusted standardized beta"))) %>%
  arrange(Analysis,Factor,Phenotype) %>%
  mutate(Factor=short_factor(as.character(Factor)),Phenotype=unname(pheno_labels[as.character(Phenotype)]),Analysis=as.character(Analysis)) %>%
  select(Factor,Phenotype,Analysis,N,Estimate,`P-value`,FDR)
stopifnot(nrow(table_s5)==70L,!anyDuplicated(table_s5[c("Factor","Phenotype","Analysis")]))
workbook("Table_S5_Phenotype_Associations.xlsx",table_s5)

# Normalize display labels, without changing original assay IDs or statistics.
view_display <- c(Femur_mRNA="Femoral mRNA",Microbiome="Duodenal microbiota",jejunum_mRNA="Jejunal mRNA",
  miRNA="Jejunal miRNA",Blood_Biomarkers="Plasma biomarkers",`Femur mRNA`="Femoral mRNA",
  `Jejunum mRNA`="Jejunal mRNA",`Blood biomarkers`="Plasma biomarkers")
format_view <- function(x) {
  x <- as.character(x); idx <- match(x,names(view_display)); ok <- !is.na(idx)
  x[ok] <- unname(view_display[idx[ok]]); x
}
formatted_tables <- vector("list",6L)
for(i in seq_along(table_specs)) {
  sp <- table_specs[[i]]
  if(!exists(sp$file,envir=manuscript_tables,inherits=FALSE)) stop("Table not calculated: ",sp$file)
  d <- get(sp$file,envir=manuscript_tables,inherits=FALSE)
  # The source scripts use Factor/Variable internally; the supplied workbook
  # headers use Latent factor/Effect. Retain the exact source column order.
  stopifnot(ncol(d)==length(sp$headers))
  if("Factor" %in% names(d)) d$Factor <- short_factor(as.character(d$Factor))
  for(v in intersect(c("Molecular view","Molecular view 1","Molecular view 2"),names(d))) d[[v]] <- format_view(d[[v]])
  names(d) <- sp$headers
  formatted_tables[[i]] <- d
  if(any(vapply(d,function(x) is.character(x)&&any(grepl("^Renal mRNA$|^Kidney_mRNA$",x),na.rm=TRUE),logical(1)))) stop("Excluded view in manuscript table")
}
stopifnot(nrow(formatted_tables[[1]])==16L,nrow(formatted_tables[[4]])==15L,
          nrow(formatted_tables[[5]])==70L,
          nrow(formatted_tables[[6]])==nrow(distinct(bind_rows(edge_A,edge_B),From,To)))

# Original publication design: title/notes rows 1–3, blank row 4, headings row 5,
# black Times New Roman, horizontal rules, six decimals/scientific P and FDR,
# significant FDR bold. Numbers stay numeric and retain full stored precision.
add_manuscript_sheet <- function(wb,sp,d) {
  nm <- sp$sheet; nr <- nrow(d); nc <- ncol(d); cols <- seq_len(nc); rr <- seq_len(nr)+5L
  openxlsx::addWorksheet(wb,nm,gridLines=FALSE)
  for(i in 1:3) {
    openxlsx::mergeCells(wb,nm,cols=cols,rows=i)
    openxlsx::writeData(wb,nm,sp$notes[i],startRow=i,startCol=1,colNames=FALSE)
    openxlsx::addStyle(wb,nm,openxlsx::createStyle(fontName="Times New Roman",fontSize=if(i==1)20 else 18,
      textDecoration=if(i==1)"bold" else NULL,wrapText=TRUE,valign="center"),rows=i,cols=cols,gridExpand=TRUE)
  }
  openxlsx::setRowHeights(wb,nm,rows=1:3,heights=33.95)
  openxlsx::setRowHeights(wb,nm,rows=4,heights=15.75)
  header <- openxlsx::createStyle(fontName="Times New Roman",fontSize=sp$header,textDecoration="bold",
    halign="center",valign="center",wrapText=TRUE,border=c("top","bottom"),borderStyle="thick",borderColour="#000000")
  openxlsx::writeData(wb,nm,d,startRow=5,colNames=TRUE,keepNA=FALSE,headerStyle=header)
  openxlsx::setRowHeights(wb,nm,rows=5,heights=sp$header_height)
  openxlsx::setColWidths(wb,nm,cols=cols,widths=sp$widths)
  if(nr>0) {
    body <- openxlsx::createStyle(fontName="Times New Roman",fontSize=sp$body,halign="center",valign="center")
    openxlsx::addStyle(wb,nm,body,rows=rr,cols=cols,gridExpand=TRUE,stack=TRUE)
    openxlsx::setRowHeights(wb,nm,rows=rr,heights=18.95)
    pcols <- grep("P-value|FDR",names(d)); fcols <- grep("FDR",names(d));
    numbercols <- which(vapply(d,is.numeric,logical(1)))
    est <- setdiff(numbercols,c(pcols,which(names(d)=="N")))
    if(length(est)) openxlsx::addStyle(wb,nm,openxlsx::createStyle(numFmt="0.000000"),rows=rr,cols=est,gridExpand=TRUE,stack=TRUE)
    if("N" %in% names(d)) openxlsx::addStyle(wb,nm,openxlsx::createStyle(numFmt="0"),rows=rr,cols=which(names(d)=="N"),gridExpand=TRUE,stack=TRUE)
    p_style <- openxlsx::createStyle(numFmt="[<0.001]0.000E+00;0.000000")
    if(length(pcols)) openxlsx::addStyle(wb,nm,p_style,rows=rr,cols=pcols,gridExpand=TRUE,stack=TRUE)
    for(j in fcols) {
      q <- as.numeric(d[[j]]); sig <- which(is.finite(q)&q<.05)
      if(length(sig)) openxlsx::addStyle(wb,nm,openxlsx::createStyle(fontName="Times New Roman",fontSize=sp$body,textDecoration="bold"),rows=sig+5L,cols=j,gridExpand=TRUE,stack=TRUE)
    }
    openxlsx::addStyle(wb,nm,openxlsx::createStyle(border="bottom",borderStyle="thick",borderColour="#000000"),rows=max(rr),cols=cols,gridExpand=TRUE,stack=TRUE)
  }
  openxlsx::freezePane(wb,nm,firstActiveRow=6)
  invisible(wb)
}
combined <- openxlsx::createWorkbook()
for(i in seq_along(table_specs)) {
  sp <- table_specs[[i]]; d <- formatted_tables[[i]]
  wb <- openxlsx::createWorkbook()
  add_manuscript_sheet(wb,sp,d)
  openxlsx::saveWorkbook(wb,file.path(journal_tab,sp$file),overwrite=TRUE)
  add_manuscript_sheet(combined,sp,d)
  message("Table S",i,": ",nrow(d)," rows")
}
openxlsx::saveWorkbook(combined,file.path(journal_tab,"Supplementary Table S1-S6.xlsx"),overwrite=TRUE)

# Export full precision audit data. Figure 7 observed/adjusted tests are already
# in the cross-omics folder; avoid a second copy of the large pairwise files.
utils::write.csv(discovery_df,file.path(main_tab,"Complete_Feature_Level_Statistics.csv"),row.names=FALSE)
utils::write.csv(all_weights_final,file.path(main_tab,"Complete_MOFA_Weights.csv"),row.names=FALSE)
utils::write.csv(adj_df,file.path(table_dir,"Figure6_Adjusted_Phenotype_Final.csv"),row.names=FALSE)
extra <- openxlsx::createWorkbook()
extra_sheets <- list(Developmental_signatures=fig4_signature_tests,
  Figure4_examples=fig4_features, Figure6_adjusted=adj_df,
  Figure7_examples=representative_pairs,Figure7_weekly_means=bind_rows(heat_data7,.id="Pair"),
  Network_thresholds=read.csv(file.path(out,"threshold_summary.csv")),ELBO_trace=elbo_traces_df)
for(nm in names(extra_sheets)) {
  openxlsx::addWorksheet(extra,nm)
  openxlsx::writeData(extra,nm,as.data.frame(extra_sheets[[nm]]),withFilter=TRUE)
  openxlsx::freezePane(extra,nm,firstRow=TRUE)
}
openxlsx::saveWorkbook(extra,file.path(main_tab,"Additional_Analysis_Statistics.xlsx"),overwrite=TRUE)
