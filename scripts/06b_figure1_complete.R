# ==============================================================================
# P-FOWL | Complete Figure 1 (a-f)
# The schematic panels a-c are newly drawn as editable vector plots from the
# study metadata and fitted model. The numerical panels d-f are the original
# computational panels, not manually entered results.
# ==============================================================================
weeks1 <- sort(unique(metadata$Timepoint))
cohort <- metadata %>% count(Strain,Timepoint,name="N") %>%
  mutate(Week=factor(Timepoint,levels=weeks1), Strain=factor(Strain,levels=c("LSL","LB")))
header1 <- theme(plot.title=element_text(face="bold",size=13,hjust=0),
                 plot.subtitle=element_text(size=10,colour="grey25"),
                 plot.margin=margin(10,12,10,12))
pa1 <- ggplot(cohort,aes(Week,Strain,fill=Strain))+
  geom_tile(width=.88,height=.72)+geom_text(aes(label=N),colour="white",fontface="bold",size=4)+
  scale_fill_manual(values=strain_colors,guide="none")+
  labs(title="(a) Experimental design",subtitle="2 strains × 7 slaughter ages · 140 hens",x="Slaughter week",y=NULL)+
  theme_classic(base_size=12)+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(face="bold"))+header1
view1 <- c("Femur_mRNA","Microbiome","jejunum_mRNA","miRNA","Blood_Biomarkers")
collection1 <- data.frame(View=view1,Label=unname(view_labels[view1]),
  N=vapply(data_list[view1],function(m) sum(colSums(is.finite(m))>0),integer(1)),
  Features=vapply(data_list[view1],nrow,integer(1))) %>%
  mutate(Label=factor(Label,levels=rev(Label)),Text=paste0("n = ",N,"  |  ",format(Features,big.mark=",",trim=TRUE)," features"))
pb1 <- ggplot(collection1,aes(y=Label))+
  geom_tile(aes(x=.5,fill=View),width=1,height=.79)+
  geom_text(aes(x=.5,label=Text,colour=View),fontface="bold",size=3.6)+
  scale_fill_manual(values=view_colors,guide="none")+
  scale_colour_manual(values=c(Femur_mRNA="#202020",Microbiome="#202020",jejunum_mRNA="white",miRNA="white",Blood_Biomarkers="white"),guide="none")+
  scale_x_continuous(limits=c(-.04,1.04),expand=c(0,0))+
  labs(title="(b) Molecular data collection",subtitle="Five aligned molecular views",x=NULL,y=NULL)+
  theme_classic(base_size=11)+theme(axis.text.x=element_blank(),axis.ticks=element_blank(),axis.line=element_blank())+header1
workflow1 <- data.frame(Y=c(3,2,1),Text=c("Standardized input matrices\nMissing observations retained",
  "MOFA2 training\nFive random initializations (1–5)",
  paste0("Selected model: Seed ",best_seed,"\n",length(factor_names)," retained latent factors")),Fill=c("#E5EDF4","#D5E4F0","#BCD5E8"))
pc1 <- ggplot(workflow1,aes(x=.5,y=Y))+
  geom_segment(data=data.frame(y=c(2.64,1.64),yend=c(2.36,1.36)),aes(x=.5,xend=.5,y=y,yend=yend),inherit.aes=FALSE,
               arrow=grid::arrow(length=grid::unit(2.2,"mm")),colour="#41627A",linewidth=.6)+
  geom_tile(aes(fill=Fill),width=.94,height=.72)+geom_text(aes(label=Text),fontface="bold",size=3.7,lineheight=.95)+
  scale_fill_identity()+scale_x_continuous(limits=c(0,1))+scale_y_continuous(limits=c(.5,3.5))+
  labs(title="(c) Multi-omics integration",subtitle="Unsupervised factor analysis")+theme_void()+header1
pd1 <- wrap_elements(full=patchwork::patchworkGrob(p_avail))+
  labs(title="(d) Sample availability across views")+header1
fig1_final <- (pa1 | pb1 | pc1) / pd1 / (pS_A | p_stability) +
  plot_layout(heights=c(1.05,1.20,1.15))
ggsave(file.path(main_fig,"Figure_1.pdf"),fig1_final,width=17,height=12,device=grDevices::cairo_pdf)
