# Supplementary QC: original primary and exploratory adjusted network sensitivity.
# No model or threshold is changed by this figure.
sens7 <- read.csv(file.path(out,"threshold_summary.csv")) %>%
  filter(Abs_rho_cutoff>=.50,Abs_rho_cutoff<=.85) %>%
  mutate(Analysis=factor(Analysis,levels=c("Observed","Adjusted")))
p_sens7 <- ggplot(sens7,aes(Abs_rho_cutoff,Retained,colour=Analysis,group=Analysis))+
  geom_vline(xintercept=.70,linetype=2,colour="grey50")+geom_line(linewidth=.85)+geom_point(size=2.2)+
  facet_wrap(~Network,nrow=1)+scale_colour_manual(values=c(Observed="#356A8A",Adjusted="#A96C41"))+
  scale_x_continuous(breaks=seq(.50,.85,.05))+
  labs(title="Cross-omics correlation threshold sensitivity",subtitle="Dashed line: manuscript threshold |ρ| ≥ 0.70; FDR < 0.05",
       x="Absolute Spearman correlation cutoff",y="Qualifying edges",colour=NULL)+
  theme_classic(base_size=12)+theme(legend.position="bottom",strip.background=element_rect(fill="grey93",colour=NA))
ggsave(file.path(supp_fig,"Figure_S2_Network_Sensitivity.pdf"),p_sens7,width=10,height=5,device=grDevices::cairo_pdf)
