# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 12 | Figure 7: cross-omics molecular networks
#
# Construct pooled observed-value Spearman networks for strain and
# developmental features. Require at least 30 pairwise complete observations
# and three distinct values per feature, adjust P-values jointly across unique
# eligible pairs, and display absolute rho ≥ 0.70 with FDR < 0.05. Select
# representative pairs for visualization and retain separate exploratory
# residual-correlation diagnostics.
# ==============================================================================

stopifnot(exists("valid_weights"), exists("discovery_df"),
          exists("data_list"), exists("metadata"))

r7_FOCUS <- c(strain_factor,time_factors)
if (length(r7_FOCUS)!=4L) stop("Expected one strain and three developmental factors")
r7_views <- intersect(c("Femur_mRNA","jejunum_mRNA",
                        "miRNA","Microbiome","Blood_Biomarkers"), names(data_list))
r7_vcol <- view_colors
r7_FDR_CUTOFF <- 0.05
r7_id <- function(v,f) paste(v,f,sep="::")
r7_view <- function(id) sub("::.*$","",id)
r7_feat <- function(id) sub("^[^:]+::","",id)
r7_star <- function(z) {
  ifelse(!is.finite(z),"",ifelse(z<.001,"***",ifelse(z<.01,"**",ifelse(z<.05,"*",""))))
}

# Eligibility is based on finite MOFA weights and feature-level adjusted
# effects, not on minimum absolute weight. Zero is finite and is retained.
# Strain network: significant strain effect adjusted for categorical week.
# Development network: significant categorical week effect adjusted for strain.
# Factor-weight ranks distinguish the display choices, but correlations are
# still exploratory and are not conditional factor effects.
r7_w <- valid_weights[valid_weights$Factor %in% r7_FOCUS &
                        valid_weights$View %in% r7_views & !is.na(valid_weights$Feature) &
                        is.finite(valid_weights$Abs_Weight),
                      c("Factor","View","Feature","Weight","Abs_Weight"),drop=FALSE]
# Exclude unresolved chicken Ensembl gene identifiers before pair enumeration.
# MOFA training and feature-level discovery retain the original input universe.
r7_excluded <- r7_w[grepl("^ENSGALG", r7_w$Feature, ignore.case=TRUE), , drop=FALSE]
utils::write.csv(r7_excluded, file.path(table_dir,"Network_Excluded_Identifiers.csv"), row.names=FALSE)
r7_w <- r7_w[!grepl("^ENSGALG", r7_w$Feature, ignore.case=TRUE), , drop=FALSE]
r7_w <- r7_w[!(r7_w$View=="miRNA" & r7_w$Feature %in% controls),,drop=FALSE]
r7_d <- discovery_df[,c("View","Feature","Strain_Adjusted_For_Week_FDR",
                        "Categorical_Week_FDR"),drop=FALSE]
r7_sel <- merge(r7_w,r7_d,by=c("View","Feature"),all=FALSE,sort=FALSE)
r7_sel$Selection_FDR <- ifelse(r7_sel$Factor==strain_factor,
                               r7_sel$Strain_Adjusted_For_Week_FDR,r7_sel$Categorical_Week_FDR)
r7_sel <- r7_sel[is.finite(r7_sel$Selection_FDR) &
                   r7_sel$Selection_FDR<r7_FDR_CUTOFF,,drop=FALSE]
r7_sel$NodeID <- r7_id(r7_sel$View,r7_sel$Feature)
r7_sel <- r7_sel[!duplicated(r7_sel[,c("Factor","NodeID")]),,drop=FALSE]
if (!nrow(r7_sel)) stop("Figure 7: no significant factor-associated features")
# Use the model and feature-level statistics from the preceding scripts.
# No top-N or correlation prefilter before BH correction.
library(dplyr)
# Resolve required objects in the same environment used by source().
r7_required <- c("r7_sel", "data_list", "metadata", "plot_dir")
r7_missing <- r7_required[!vapply(r7_required, exists, logical(1),
                                  envir = environment(), inherits = FALSE)]
if (length(r7_missing)) {
  stop("Figure 7: missing required objects: ", paste(r7_missing, collapse = ", "))
}
out <- file.path(work_dir,'Figure7_CrossOmics')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
min_n <- 30L
factors <- c(strain_factor,time_factors)
views <- c('Femur_mRNA','jejunum_mRNA','miRNA','Microbiome','Blood_Biomarkers')
mem <- r7_sel %>% filter(Factor %in% factors, View %in% views,
                         is.finite(Selection_FDR), Selection_FDR < .05, is.finite(Abs_Weight)) %>% distinct(Factor,NodeID,.keep_all=TRUE)
stopifnot(nrow(mem)>0,!anyDuplicated(metadata$SampleID),
          !any(grepl("^ENSGALG",mem$Feature,ignore.case=TRUE)))
write.csv(mem,file.path(out,'Selected_features.csv'),row.names=FALSE)
write.csv(count(mem,Factor,View),file.path(out,'Feature_counts.csv'),row.names=FALSE)
# Keep original factor memberships; developmental eligibility is shared by
# F3/F4/F6 when all have finite weights. Weights are annotations, not tests.
ids <- unique(mem$NodeID)
node <- mem[match(ids,mem$NodeID),c('NodeID','View','Feature')]
for(f in factors) {
  m <- mem[mem$Factor==f,]; k <- match(ids,m$NodeID)
  node[[f]] <- !is.na(k); node[[paste0(f,'_Weight')]] <- m$Weight[k]
}
node$Strain <- node[[strain_factor]]
node$Development <- rowSums(node[,time_factors,drop=FALSE])>0
# Align once by hen ID, retaining all finite measurements.
X <- matrix(NA_real_,nrow=nrow(node),ncol=nrow(metadata),dimnames=list(ids,as.character(metadata$SampleID)))
for(v in unique(node$View)) {
  m <- data_list[[v]]; j <- which(node$View==v)
  stopifnot(!is.null(m),!anyDuplicated(colnames(m)),!anyDuplicated(rownames(m)),all(node$Feature[j] %in% rownames(m)),all(colnames(m) %in% colnames(X)))
  X[j,match(colnames(m),colnames(X))] <- m[node$Feature[j],,drop=FALSE]
}
X[!is.finite(X)] <- NA_real_
node$Mean_LB <- rowMeans(X[,which(metadata$Strain=='LB'),drop=FALSE],na.rm=TRUE)
node$Mean_LSL <- rowMeans(X[,which(metadata$Strain=='LSL'),drop=FALSE],na.rm=TRUE)
node$Higher_in <- ifelse(node$Mean_LB>node$Mean_LSL,'LB',ifelse(node$Mean_LB<node$Mean_LSL,'LSL','Equal'))
# Descriptive, manually assigned functional categories; exact tissue
# and symbol matching only. Not an enrichment test or exhaustive annotation.
annotation <- list(
  Femur_mRNA=list('Calcium signaling'=c('PLCE1','NOS1','FGFR4'), 'Skeletal development'=c('BMP7','BMPR1A','PHEX','MGP'), 'ECM and adhesion'=c('SRC','CDH1','CDH10','MMP9','ELN','FBN3','LAMB2','CDH2','CDH11','CTNNA2','POSTN','TNR','MMP13')),
  jejunum_mRNA=list('Xenobiotic metabolism'=c('ADH1C','ADH1L','ADH6','GSTT1'),'Lipid metabolism'=c('ACOX2','HEXA','ETNPPL','SC5D'),'Phosphoinositide metabolism'=c('PI4K2B','PIP5K1B','IMPAD1','PIP4K2A','PI4KB'),'Epithelial organization'=c('ALCAM','CLDN2','ST14','AXIN2'),'Calcium handling'='CALB1'))
node$Function <- ''
for(v in names(annotation)) for(k in names(annotation[[v]])) {
  j <- which(node$View==v & node$Feature %in% annotation[[v]][[k]])
  node$Function[j] <- ifelse(node$Function[j]=='',k,paste(node$Function[j],k,sep='; '))
}
write.csv(node,file.path(out,'Feature_annotations.csv'),row.names=FALSE)
# Exploratory sensitivity analysis: residualize each feature using the additive
# strain + categorical-week model on its own observed measurements. These
# residual-based correlations are not the primary Figure 7 network estimates.
R <- X; R[] <- NA_real_
for(i in seq_len(nrow(X))) {
  ok <- is.finite(X[i,]) & !is.na(metadata$Strain) & is.finite(metadata$Timepoint)
  if(sum(ok)<min_n || length(unique(metadata$Strain[ok]))<2 || length(unique(metadata$Timepoint[ok]))<2 || length(unique(X[i,ok]))<3) next
  d <- data.frame(y=X[i,ok],strain=factor(metadata$Strain[ok]),week=factor(metadata$Timepoint[ok]))
  fit <- lm(y~strain+week,data=d)
  if(df.residual(fit)>0) R[i,ok] <- residuals(fit)
}
# Test only cross-view pairs eligible for at least one network. Each unique
# pair is tested once per analysis, with a single BH family per analysis.
# Pairwise ranks are recomputed after missing-value filtering, as in cor.test.
run <- function(M,label) {
  blocks <- list(); b <- 0L; attempted <- 0L
  for(vv in combn(intersect(views,unique(node$View)),2,simplify=FALSE)) {
    ia <- which(node$View==vv[1]); ib <- which(node$View==vv[2]); rows <- vector('list',length(ia))
    for(h in seq_along(ia)) {
      i <- ia[h]; js <- ib[(node$Strain[i]&node$Strain[ib]) | (node$Development[i]&node$Development[ib])]
      attempted <- attempted+length(js)
      n <- integer(length(js)); rho <- p <- rep(NA_real_,length(js))
      for(k in seq_along(js)) {
        j <- js[k]; ok <- is.finite(M[i,]) & is.finite(M[j,]); n[k] <- sum(ok)
        if(n[k]<min_n) next
        x <- M[i,ok]; y <- M[j,ok]
        if(length(unique(x))<3 || length(unique(y))<3) next
        r <- cor(rank(x),rank(y)); if(!is.finite(r)) next
        r <- max(-1,min(1,r)); rho[k] <- r
        p[k] <- if(abs(r)==1) 0 else 2*pt(-abs(r)*sqrt((n[k]-2)/(1-r*r)),df=n[k]-2)
      }
      keep <- which(is.finite(p)); j <- js[keep]
      if(length(keep)) rows[[h]] <- data.frame(From=ids[i],To=ids[j],View_From=vv[1],View_To=vv[2],N=n[keep],Spearman_rho=rho[keep],p_value=p[keep],Strain=node$Strain[i]&node$Strain[j],Development=node$Development[i]&node$Development[j])
    }
    b <- b+1L; blocks[[b]] <- bind_rows(rows)
    message(label,': ',paste(vv,collapse=' / '),' completed')
  }
  z <- bind_rows(blocks); if(!nrow(z)) stop('No estimable pairs: ',label)
  z$BH_FDR <- p.adjust(z$p_value,'BH'); z$Number_Tests_In_BH_Family <- nrow(z)
  z$Sign <- ifelse(z$Spearman_rho>0,'Positive',ifelse(z$Spearman_rho<0,'Negative','Zero'))
  for(e in c('From','To')) {
    k <- match(z[[e]],node$NodeID)
    z[[paste0(e,'_Function')]] <- node$Function[k]
    z[[paste0(e,'_Higher_in')]] <- node$Higher_in[k]
    for(f in factors) z[[paste(e,f,'Weight',sep='_')]] <- node[[paste0(f,'_Weight')]][k]
  }
  write.csv(z,file.path(out,paste0(label,'_all_tests.csv')),row.names=FALSE)
  write.csv(filter(z,BH_FDR<.05),file.path(out,paste0(label,'_all_FDR_significant.csv')),row.names=FALSE)
  write.csv(data.frame(Analysis=label,Attempted=attempted,Estimable=nrow(z),Excluded=attempted-nrow(z)),file.path(out,paste0(label,'_test_counts.csv')),row.names=FALSE)
  z
}
u <- run(X,'Observed'); au <- run(R,'Adjusted')
summary_tables <- function(z,label) {
  ts <- list(); vs <- list(); fs <- list(); k <- 0L
  for(g in c('Strain','Development')) for(t in seq(30,90,5)/100) {
    k <- k+1L; a <- z[z[[g]],]; s <- a[a$BH_FDR<.05 & abs(a$Spearman_rho)>=t,]; linked <- unique(c(s$From,s$To)); nn <- node[node$NodeID %in% linked,]
    ts[[k]] <- data.frame(Analysis=label,Network=g,Abs_rho_cutoff=t,Tested=nrow(a),Retained=nrow(s),Positive=sum(s$Spearman_rho>0),Negative=sum(s$Spearman_rho<0),Features=nrow(nn),Annotated=sum(nn$Function!=''))
    vs[[k]] <- data.frame(Analysis=label,Network=g,Abs_rho_cutoff=t,View=views,Features=as.integer(table(factor(nn$View,levels=views))))
    if(nrow(nn)) fs[[k]] <- cbind(data.frame(Analysis=label,Network=g,Abs_rho_cutoff=t),nn)
  }
  list(threshold=bind_rows(ts),view=bind_rows(vs),functional=bind_rows(fs))
}
a <- summary_tables(u,'Observed'); b <- summary_tables(au,'Adjusted')
for(k in names(a)) write.csv(bind_rows(a[[k]],b[[k]]),file.path(out,paste0(k,'_summary.csv')),row.names=FALSE)
ns <- function(z,label) z %>% group_by(View_From,View_To) %>% summarise(Tests=n(),Min_N=min(N),Median_N=median(N),Max_N=max(N),.groups='drop') %>% mutate(Analysis=label)
write.csv(bind_rows(ns(u,'Observed'),ns(au,'Adjusted')),file.path(out,'Paired_sample_size_summary.csv'),row.names=FALSE)
# Matched observed/adjusted statistics, without imposing a display threshold.
cmp <- merge(u[,c('From','To','N','Spearman_rho','BH_FDR')],au[,c('From','To','N','Spearman_rho','BH_FDR')],by=c('From','To'),all=TRUE,suffixes=c('_Observed','_Adjusted'))
write.csv(cmp,file.path(out,'Observed_vs_adjusted.csv'),row.names=FALSE)
print(bind_rows(a$threshold,b$threshold)); message('Results saved in ',out)




edge_A <- u %>% filter(Strain,BH_FDR<.05,abs(Spearman_rho)>=.70)
edge_B <- u %>% filter(Development,BH_FDR<.05,abs(Spearman_rho)>=.70)
make_circos <- function(e,title) {
  if(!nrow(e)) return(ggplot()+theme_void()+labs(title=title,subtitle="No qualifying pairs"))
  n <- node[match(unique(c(e$From,e$To)),node$NodeID),]
  n <- n[order(match(n$View,views),n$Feature),]
  gap <- .20; step <- (2*pi-gap*length(unique(n$View)))/nrow(n)
  n$theta <- pi/2-((seq_len(nrow(n))-.5)*step+(match(n$View,unique(n$View))-1)*gap)
  n$angle <- n$theta*180/pi+ifelse(cos(n$theta)<0,180,0)
  n$hjust <- ifelse(cos(n$theta)<0,1,0)
  n$face <- ifelse(n$View %in% c("Femur_mRNA","jejunum_mRNA","Microbiome"),"italic","plain")
  sectors <- bind_rows(lapply(split(n,n$View),function(d){
    t <- seq(min(d$theta)-step/2,max(d$theta)+step/2,length.out=100)
    data.frame(x=c(1.47*cos(t),1.62*cos(rev(t))),y=c(1.47*sin(t),1.62*sin(rev(t))),View=d$View[1])}))
  outer <- n %>% group_by(View) %>% summarise(theta=mean(range(theta)),.groups="drop")
  outer$Label <- c(Femur_mRNA="Femur",jejunum_mRNA="Jejunum",miRNA="miRNA",Blood_Biomarkers="Plasma",Microbiome="Microbiota")[as.character(outer$View)]
  outer$angle <- outer$theta*180/pi-90
  outer$angle <- (outer$angle+90) %% 180-90
  t <- seq(0,1,length.out=60)
  paths <- bind_rows(lapply(seq_len(nrow(e)),function(i){
    a <- n$theta[match(e$From[i],n$NodeID)]; b <- n$theta[match(e$To[i],n$NodeID)]
    data.frame(x=(1-t)^3*cos(a)+t^3*cos(b),y=(1-t)^3*sin(a)+t^3*sin(b),Edge=i,Sign=e$Sign[i])}))
  ggplot()+geom_path(data=paths,aes(x,y,group=Edge,colour=Sign),alpha=.45,linewidth=.45)+
    geom_polygon(data=sectors,aes(x,y,group=View,fill=View))+
    geom_text(data=n,aes(x=1.02*cos(theta),y=1.02*sin(theta),label=Feature,angle=angle,hjust=hjust,fontface=face),size=2.5)+
    geom_text(data=outer,aes(x=1.74*cos(theta),y=1.74*sin(theta),label=Label,angle=angle),size=3.2,fontface="bold")+
    scale_fill_manual(values=r7_vcol,guide="none")+
    scale_colour_manual(values=c(Positive="#C33C42",Negative="#397CB9"),name="Correlation")+
    coord_fixed(xlim=c(-1.94,1.94),ylim=c(-1.94,1.94),clip="off")+theme_void()+
    labs(title=title,subtitle=sprintf("%d associations; %d features; |rho| >= 0.70",nrow(e),nrow(n)))+
    theme(legend.position="bottom",plot.title=element_text(face="bold",size=11),plot.subtitle=element_text(size=9))
}
panel_A <- make_circos(edge_A,"A. Strain-associated network (F2)")
panel_B <- make_circos(edge_B,"B. Development-associated network (F3/F4/F6)")
# Reviewed display choices; eligibility is checked against freshly computed edges.
pick_named_pair <- function(edges, first, second, expected_sign) {
  hit <- edges %>% filter((From==first & To==second) | (From==second & To==first))
  if(nrow(hit)!=1L || sign(hit$Spearman_rho[1])!=expected_sign)
    stop("Reviewed pair is absent or has changed sign: ", first," / ",second)
  hit$Key <- paste(hit$From,hit$To,sep="||")
  hit
}
pairs_A <- bind_rows(
 pick_named_pair(edge_A,"Femur_mRNA::GREB1","jejunum_mRNA::CALB1",1),
 pick_named_pair(edge_A,"Femur_mRNA::BMP7","jejunum_mRNA::CALB1",1),
 pick_named_pair(edge_A,"Femur_mRNA::KYNU","Blood_Biomarkers::Estradiol",-1),
 pick_named_pair(edge_A,"jejunum_mRNA::ADH1L","miRNA::miR-7460-3p",-1)) %>% mutate(Network="Strain")
pairs_B <- bind_rows(
 pick_named_pair(edge_B,"Femur_mRNA::NFATC1","jejunum_mRNA::CALB1",1),
 pick_named_pair(edge_B,"Femur_mRNA::IHH","jejunum_mRNA::CLDN2",1),
 pick_named_pair(edge_B,"Femur_mRNA::G0S2","jejunum_mRNA::CALB1",-1),
 pick_named_pair(edge_B,"Femur_mRNA::ALDOB","jejunum_mRNA::CALB1",-1)) %>% mutate(Network="Development")
representative_pairs <- bind_rows(pairs_A,pairs_B)
stopifnot(nrow(representative_pairs)==8L,!anyDuplicated(representative_pairs$Key))
short_view7 <- c(Femur_mRNA="femur",jejunum_mRNA="jejunum",miRNA="miRNA",Blood_Biomarkers="plasma",Microbiome="microbiota")
label7 <- function(id) paste0(r7_feat(id)," (",unname(short_view7[sub("::.*$","",id)]),")")
# Weekly summaries use matched hens for each pair; heatmaps display means.
weekly_summary7 <- function(e) {
  ok <- is.finite(X[e$From,]) & is.finite(X[e$To,])
  stopifnot(sum(ok)==e$N)
  m <- metadata[match(colnames(X)[ok],metadata$SampleID),]
  d <- bind_rows(lapply(c(e$From,e$To),function(id) data.frame(
    Strain=m$Strain, Timepoint=m$Timepoint, Value=as.numeric(X[id,ok]),
    Feature=if(id==e$From) "Feature 1" else "Feature 2")))
  stopifnot(!anyNA(d$Strain),!anyNA(d$Timepoint))
  d %>% group_by(Feature,Strain,Timepoint) %>%
    summarise(N=n(),Mean=mean(Value),SEM=sd(Value)/sqrt(N),.groups="drop") %>%
    mutate(Feature=factor(Feature,levels=c("Feature 1","Feature 2")),
           Strain=factor(Strain,levels=c("LB","LSL")),
           Xpos=Timepoint + ifelse(Strain=="LB",-.19,.19) +
             ifelse(Feature=="Feature 1",-.085,.085))
}
# Four compact paired heatmaps with a common, symmetric color scale.
weeks7 <- c(16,17,18,20,21,22,23)
heat_data7 <- lapply(seq_len(nrow(pairs_B)), function(i) {
  e <- pairs_B[i,]
  weekly_summary7(e) %>% mutate(
    ID=ifelse(Feature=="Feature 1",e$From,e$To),
    Row=ifelse(Feature=="Feature 1",2,1),
    Week=factor(Timepoint,levels=weeks7))
})
heat_lim7 <- max(abs(unlist(lapply(heat_data7,function(d) d$Mean))),na.rm=TRUE)
stopifnot(is.finite(heat_lim7),heat_lim7>0)
make_heatmap7 <- function(e,h) {
  ids <- c(e$From,e$To)
  ann <- data.frame(Row=c(2,1),View=sub("::.*$","",ids))
  # Numeric x positions allow a narrow tissue annotation strip at left.
  h$WeekIndex <- match(h$Timepoint,weeks7)
  ann <- bind_rows(lapply(c("LB","LSL"),function(st) mutate(ann,Strain=factor(st,levels=c("LB","LSL")))))
  ggplot(h,aes(WeekIndex,Row))+
    geom_tile(aes(fill=Mean),width=.96,height=.91,colour="white",linewidth=.25)+
    geom_tile(data=ann,aes(x=.32,y=Row,colour=View),inherit.aes=FALSE,
              width=.13,height=.91,fill=NA,linewidth=1.5)+
    facet_grid(Strain~.,switch="y",drop=FALSE,labeller=labeller(Strain=c(LB="<span style='color:#E41A1C'>LB</span>",LSL="<span style='color:#1B7837'>LSL</span>")))+
    scale_colour_manual(values=view_colors,guide="none")+
    scale_fill_gradient2(low="#2166AC",mid="#F7F7F7",high="#B2182B",
                         midpoint=0,limits=c(-heat_lim7,heat_lim7),name="Mean observed Z-score",na.value="grey85")+
    scale_x_continuous(breaks=1:7,labels=weeks7,limits=c(.15,7.5),expand=expansion(mult=0))+
    scale_y_continuous(breaks=c(1,2),labels=rev(vapply(ids,r7_feat,character(1))),limits=c(.5,2.5),expand=expansion(mult=0))+
    labs(title=paste(vapply(ids,label7,character(1)),collapse=" – "),
         subtitle=sprintf("ρ = %+.3f | N = %d | FDR = %.1e",e$Spearman_rho,e$N,e$BH_FDR),x=NULL,y=NULL)+
    theme_minimal(base_size=10)+theme(panel.grid=element_blank(),
                                      axis.text.x=element_text(size=8),axis.text.y=element_text(size=10,face="italic",colour="grey10"),
                                      strip.placement="outside",strip.background=element_rect(fill="grey97",colour=NA),
                                      strip.text.y.left=ggtext::element_markdown(angle=0,face="bold",size=10),
                                      panel.spacing.y=grid::unit(2,"mm"),plot.title=element_text(size=10,face="bold"),
                                      plot.subtitle=element_text(size=9,colour="grey15"),legend.position="bottom",plot.margin=margin(4,5,4,5))+
    guides(fill=guide_colourbar(barwidth=grid::unit(45,"mm"),barheight=grid::unit(3,"mm")))
}
# Panel C: individual matched hens, pooled Spearman annotation.
make_scatter7 <- function(e) {
  ok <- is.finite(X[e$From,]) & is.finite(X[e$To,])
  stopifnot(sum(ok)==e$N)
  d <- data.frame(x=as.numeric(X[e$From,ok]), y=as.numeric(X[e$To,ok]),
                  Strain=metadata$Strain[match(colnames(X)[ok],metadata$SampleID)])
  stopifnot(!anyNA(d$Strain))
  stopifnot(abs(cor(d$x,d$y,method="spearman")-e$Spearman_rho)<1e-6)
  ggplot(d,aes(x,y,colour=Strain))+
    geom_hline(yintercept=0,colour="grey90",linewidth=.3)+
    geom_vline(xintercept=0,colour="grey90",linewidth=.3)+
    geom_smooth(aes(group=1),method="lm",formula=y~x,colour="grey25",fill="grey75",linewidth=.6,alpha=.20,se=TRUE)+
    geom_point(size=1.8,alpha=.75)+
    scale_colour_manual(values=strain_colors,limits=c("LB","LSL"),name="Strain")+
    labs(title=sprintf("ρ = %+.3f | N = %d",e$Spearman_rho,e$N),
         subtitle=sprintf("FDR = %.1e",e$BH_FDR),
         x=paste0(label7(e$From)," (Z-score)"),
         y=paste0(label7(e$To)," (Z-score)"))+
    theme_classic(base_size=10)+theme(legend.position="bottom",
                                      plot.title=element_text(size=10,face="bold"),plot.subtitle=element_text(size=9,colour="grey15"),
                                      axis.title=element_text(size=8),axis.text=element_text(size=8),
                                      plot.margin=margin(5,7,5,7))
}
panel_C <- wrap_plots(lapply(seq_len(4),function(i) make_scatter7(pairs_A[i,])),
                      ncol=2,byrow=TRUE,guides="collect")+
  plot_annotation(title="C. Representative strain-associated correlations",
                  theme=theme(plot.title=element_text(face="bold",size=12))) &
  theme(legend.position="bottom")
panel_D <- wrap_plots(lapply(seq_len(4),function(i) make_heatmap7(pairs_B[i,],heat_data7[[i]])),
                      ncol=2,byrow=TRUE,guides="collect")+
  plot_annotation(title="D. Representative developmental associations",
                  caption="Age at slaughter (weeks)",
                  theme=theme(plot.title=element_text(face="bold",size=12),plot.caption=element_text(hjust=.5,size=9))) &
  theme(legend.position="bottom")
# Convert nested patchworks to grobs so their headings survive the outer assembly.
# Upper row supplies strain key; lower row supplies heatmap scale.
# Harmonize existing Circos headings without changing network data.
refine_circos7 <- function(p) {
  sub <- p$labels$subtitle
  if (is.character(sub)) p <- p + labs(subtitle=gsub("|rho| >=", "|ρ| ≥", sub, fixed=TRUE))
  p + theme(plot.title=element_text(face="bold",size=12),plot.subtitle=element_text(size=9))
}
panel_A <- refine_circos7(panel_A)
panel_B <- refine_circos7(panel_B) + theme(legend.position="none")


figure7 <- ((panel_A | wrap_elements(full=patchwork::patchworkGrob(panel_C))) /
              (panel_B | wrap_elements(full=patchwork::patchworkGrob(panel_D)))) +
  plot_layout(widths=c(1,1.5),heights=c(1,1))
ggsave(file.path(plot_dir,"Figure_7.pdf"),figure7,width=16,height=12,device=grDevices::cairo_pdf)
utils::write.csv(representative_pairs,file.path(table_dir,"Figure7_Representative_Pairs.csv"),row.names=FALSE)
stopifnot(!any(grepl("^ENSGALG",r7_feat(c(representative_pairs$From,representative_pairs$To)),ignore.case=TRUE)))


network_table <- u %>% filter(BH_FDR<.05,abs(Spearman_rho)>=.70) %>% arrange(desc(abs(Spearman_rho))) %>% transmute(`Feature 1`=r7_feat(From),`Molecular view 1`=View_From,`Feature 2`=r7_feat(To),`Molecular view 2`=View_To,N,`Spearman rho`=Spearman_rho,`P-value`=p_value,FDR=BH_FDR,Network=case_when(Strain & Development~"F2 and F3/F4/F6",Strain~"F2",TRUE~"F3/F4/F6"))
workbook("Table_S6_Cross_Omics_Associations.xlsx",network_table)
write.csv(network_table,file.path(main_tab,"Figure7_Eligible_Pairs.csv"),row.names=FALSE)
