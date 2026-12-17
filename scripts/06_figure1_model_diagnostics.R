# ==============================================================================
# P-FOWL | Five-view multi-omics integration
# 06 | Figure 1d–f and supplementary model convergence
#
# Generate the computational panels of Figure 1: sample availability, final
# ELBO and matched-factor reproducibility. Export the convergence diagnostic
# and audit the input checksums and potential normalization controls. Figure
# 1a–c are schematic panels assembled separately.
# ==============================================================================

message("Generating supplementary model diagnostics...")
elbo_summary <- diagnostics_df %>% mutate(Seed=factor(paste("Seed",seed),levels=paste("Seed",seeds_to_test)),Selected=seed==best_seed)
pS_A <- ggplot(elbo_summary,aes(Seed,final_elbo))+
  geom_point(aes(shape=Selected,colour=Selected),size=3.8)+
  geom_text(aes(label=sprintf("%.1f",final_elbo)),vjust=-1,size=3.2)+
  scale_shape_manual(values=c("FALSE"=16,"TRUE"=17),guide="none")+
  scale_colour_manual(values=c("FALSE"="grey45","TRUE"="#D18B24"),guide="none")+
  scale_y_continuous(expand=expansion(mult=c(.12,.24)))+
  labs(title="(e) MOFA2 model selection",subtitle="Triangle: selected model",x=NULL,y="Final ELBO")+theme_classic(base_size=12)
# Use actual stored trace positions, not invented iterations. MOFA2 versions
# differ in whether ELBO is recorded at every iteration or intermittently.
elbo_traces_df <- bind_rows(lapply(seeds_to_test,function(i){
  e <- tryCatch(as.numeric(trained_models[[as.character(i)]]@training_stats$elbo),error=function(e)numeric())
  data.frame(Seed=rep(paste("Seed",i),length(e)),Trace_position=seq_along(e),ELBO=e)
})) %>% filter(is.finite(ELBO)) %>% group_by(Seed) %>% arrange(Trace_position,.by_group=TRUE) %>% mutate(Record=row_number(),Delta=ELBO-last(ELBO)) %>% ungroup()
utils::write.csv(elbo_traces_df,file.path(table_dir,"ELBO_Finite_Trace.csv"),row.names=FALSE)
# Show later half of finite records for each seed, relative to its final ELBO.
late <- elbo_traces_df %>% group_by(Seed) %>% filter(Record>=max(1,ceiling(n()/2))) %>% ungroup()
pS_B <- ggplot(late,aes(Record,Delta,colour=Seed))+
  geom_hline(yintercept=0,colour="grey80")+geom_line(linewidth=.8)+geom_point(size=.7)+
  labs(title="B. Late ELBO convergence",subtitle="Later half of finite records; relative to final ELBO",x="Finite ELBO record",y="ELBO minus final ELBO",colour=NULL)+theme_classic(base_size=12)+theme(legend.position="bottom")
if(nrow(late)==0) pS_B <- ggplot()+theme_void()+labs(title="B. ELBO trace unavailable")

core_factor_stats <- factor_stats_df
core_factor_stats$Selected_MOFA_Seed <- best_seed
core_factor_stats$Selected_Model_ELBO <- best_row$final_elbo
core_factor_stats$Retained_Factors <- ncol(f_best)
# Supplementary Figure S1: one concise, reproducible model-convergence table.
# These values come from the same five-seed diagnostics used in Figure S1.
# Preserve original numeric precision in CSV (formatting only affects plot labels).
s1_model_table <- diagnostics_df
s1_model_table$Selected_Model <- s1_model_table$seed == best_seed
s1_model_table$ELBO_Difference_From_Selected <-
  s1_model_table$final_elbo - best_row$final_elbo
s1_model_table <- s1_model_table[, c(
  "seed", "n_iter", "final_elbo", "n_factors", "elbo_rel_var_tail",
  "converged", "Selected_Model", "ELBO_Difference_From_Selected")]
names(s1_model_table) <- c(
  "Seed", "Training_Iterations", "Final_ELBO", "Retained_Factors",
  "ELBO_Tail_Relative_Variance", "Converged", "Selected_Model",
  "ELBO_Difference_From_Selected")
supplement_csv(s1_model_table, "S9_SuppFigureS1_ELBO_Model_Diagnostics.csv")

supplement_csv(core_factor_stats, "S1_MOFA_Factor_Associations.csv")

# Complete assignment table includes unmatched and undefined factors.
stability_grid <- stability %>% mutate(Best_Factor=factor(Best_Factor,levels=rev(factor_names)),Seed=factor(Seed,levels=paste0("Seed",setdiff(seeds_to_test,best_seed))))
p_stability <- ggplot(stability_grid,aes(Seed,Best_Factor,fill=abs(Signed_Cor)))+
  geom_tile(colour="white")+geom_text(aes(label=ifelse(Status=="Matched",sprintf("%.2f",abs(Signed_Cor)),ifelse(Status=="Undefined correlations","U","M"))),size=3.5)+
  scale_fill_gradient(low="white",high="#397CB9",limits=c(0,1),na.value="grey85",name="Absolute r")+
  labs(title="(f) Factor reproducibility",subtitle=paste("Reference: Seed",best_seed,"| M: unmatched; U: undefined"),x=NULL,y="Reference factor")+theme_classic(base_size=12)
supp_fig_s1 <- ((pS_A | pS_B) / p_stability)+plot_layout(heights=c(1,1.15))
availability <- bind_rows(lapply(names(data_list),function(v) data.frame(View=v,SampleID=colnames(data_list[[v]]),Observed_Features=colSums(is.finite(data_list[[v]]))))) %>% left_join(metadata,by="SampleID")
supplement_csv(availability,"S14_Sample_Availability.csv")
ordered_meta <- metadata %>% arrange(Strain,Timepoint,SampleID) %>% mutate(Position=row_number())
availability <- availability %>% left_join(ordered_meta %>% select(SampleID,Position),by="SampleID")
view_labels <- c(Femur_mRNA="Femur mRNA",Microbiome="Duodenal microbiota",jejunum_mRNA="Jejunal mRNA",miRNA="Jejunal miRNA",Blood_Biomarkers="Plasma biomarkers")
counts <- availability %>% group_by(View) %>% summarise(N=sum(Observed_Features>0),.groups="drop")
vl <- setNames(paste0(view_labels[counts$View]," (n = ",counts$N,")"),counts$View)
blocks <- ordered_meta %>% group_by(Strain,Timepoint) %>% summarise(xmin=min(Position)-.5,xmax=max(Position)+.5,x=mean(Position),.groups="drop")
str_blocks <- ordered_meta %>% group_by(Strain) %>% summarise(xmin=min(Position)-.5,xmax=max(Position)+.5,x=mean(Position),.groups="drop")
p_avail <- ggplot(availability,aes(Position,factor(View,levels=rev(names(view_labels))),fill=ifelse(Observed_Features>0,as.character(View),"Missing")))+
  geom_tile(width=1,height=.92)+scale_fill_manual(values=c(view_colors,Missing="grey85"),breaks="Missing",name=NULL)+
  scale_y_discrete(labels=vl)+scale_x_continuous(limits=c(.5,nrow(ordered_meta)+.5),expand=c(0,0))+
  theme_classic(base_size=12)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),legend.position="bottom")+labs(x="Individual hens ordered by strain and slaughter week",y=NULL)
p_str <- ggplot(str_blocks)+geom_rect(aes(xmin=xmin,xmax=xmax,ymin=0,ymax=1,fill=Strain),colour="white")+geom_text(aes(x=x,y=.5,label=Strain),colour="white",fontface="bold")+scale_fill_manual(values=strain_colors,guide="none")+scale_x_continuous(limits=c(.5,nrow(ordered_meta)+.5),expand=c(0,0))+theme_void()
p_week <- ggplot(blocks)+geom_rect(aes(xmin=xmin,xmax=xmax,ymin=0,ymax=1),fill="grey85",colour="white")+geom_text(aes(x=x,y=.5,label=Timepoint),size=3)+scale_x_continuous(limits=c(.5,nrow(ordered_meta)+.5),expand=c(0,0))+theme_void()
p_avail <- (p_str / p_week / p_avail)+plot_layout(heights=c(.35,.35,4))
ggsave(file.path(main_fig,"Figure_1D_Sample_Availability.pdf"),p_avail,width=11,height=4.5,device=grDevices::cairo_pdf)

utils::write.csv(all_weights_final,file.path(table_dir,"All_MOFA_Weights.csv"),row.names=FALSE)
utils::write.csv(discovery_df,file.path(table_dir,"Feature_Statistics.csv"),row.names=FALSE)
utils::write.csv(weight_qc_df,file.path(table_dir,"Weight_Matching_QC.csv"),row.names=FALSE)
write.csv(data.frame(File=c("Metadata.csv",unname(data_files),"Growth_Bone_Phenotypes.csv"),MD5=unname(tools::md5sum(file.path(input_dir,c("Metadata.csv",unname(data_files),"Growth_Bone_Phenotypes.csv"))))),file.path(table_dir,"Input_checksums.csv"),row.names=FALSE)
# Audit possible reference controls without silently changing the trained model.
controls <- grep("quail.?18s|cel.?mir.?39|snord21",rownames(data_list$miRNA),ignore.case=TRUE,value=TRUE)
writeLines(c("Potential normalization controls: verify against laboratory records",controls),file.path(table_dir,"Normalization_control_audit.txt"))
if(length(controls)) warning("Potential normalization controls detected; verify before submission.")

ggsave(file.path(main_fig,"Figure_1E_Model_Selection.pdf"),pS_A,width=7,height=4,device=grDevices::cairo_pdf)
ggsave(file.path(main_fig,"Figure_1F_Factor_Reproducibility.pdf"),p_stability,width=7,height=4,device=grDevices::cairo_pdf)
# Export convergence; stability is part of Figure 1.
ggsave(file.path(supp_fig,"Figure_S1_Model_Convergence.pdf"),pS_B,width=8,height=5,device=grDevices::cairo_pdf)


