#!/usr/bin/env Rscript
# Publication-ready figure rebuild from retained manuscript-linked Source Data.
# Does not recreate missing raw object-level analysis history.
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(tidyr);library(patchwork);library(ggrepel);library(readr);library(scales)})
args <- commandArgs(trailingOnly=TRUE)
repo <- if(length(args)>=1) args[1] else "../04_Code_Repository"
out <- if(length(args)>=2) args[2] else file.path(dirname(repo),"06_Discover_Oncology","figures")
out <- Sys.getenv("CD44_FIGURE_OUT", unset=out)
dir.create(out,recursive=TRUE,showWarnings=FALSE); src<-Sys.getenv("CD44_SOURCE_DIR", unset=file.path(repo,"source_data"))
rd<-function(f){p<-file.path(src,f);if(!file.exists(p))stop("Missing Source Data: ",p);as_tibble(read.csv(p,check.names=FALSE,stringsAsFactors=FALSE))}
pal<-c("Macrophage"="#007C91","Other myeloid"="#6B7280","Axis-high"="#B45A3C","Axis-low"="#315B7D","Epithelial"="#78558C","Tumor"="#007C91","Adjacent normal"="#A7A9AC","GSE135337"="#315B7D","GSE222315"="#007C91","Inflammatory macrophage"="#B45A3C","MHC-II macrophage"="#315B7D")
th<-function(sz=9) {sz<-max(8.6,sz); theme_classic(base_size=sz,base_family="Arial")+theme(axis.line=element_line(linewidth=.35,colour="#263238"),axis.ticks=element_line(linewidth=.3,colour="#263238"),axis.text=element_text(colour="#263238",size=sz-.4),axis.title=element_text(colour="#263238",size=sz),legend.title=element_text(size=sz-.2,face="bold"),legend.text=element_text(size=sz-.6),strip.text=element_text(size=sz,face="bold",colour="#17324D"),plot.title=element_blank(),plot.subtitle=element_blank(),panel.grid=element_blank(),legend.key=element_blank(),plot.margin=margin(7,8,7,7))}
tagth<-theme(plot.tag=element_text(family="Arial",face="bold",size=11,colour="#17324D"),plot.tag.position=c(0,1),plot.tag.location="plot")
savefig<-function(p,n,w=183,h=140){only<-Sys.getenv("CD44_RENDER_ONLY",unset="");if(nzchar(only)&&!n%in%strsplit(only,",")[[1]])return(invisible(NULL));f<-file.path(out,n);svglite::svglite(paste0(f,".svg"),width=w/25.4,height=h/25.4);print(p);dev.off();cairo_pdf(paste0(f,".pdf"),width=w/25.4,height=h/25.4,family="Arial");print(p);dev.off();ragg::agg_tiff(paste0(f,".tiff"),width=w/25.4,height=h/25.4,units="in",res=600,compression="lzw",background="white");print(p);dev.off();ragg::agg_png(paste0(f,"_preview.png"),width=w/25.4,height=h/25.4,units="in",res=180,background="white");print(p);dev.off()}

# Figures 1, 5 and S7 are produced by submission_figures_R.R; historical Python renderers are retained for provenance.
# Fig 2: discovery annotation and patient-level composition.
u2<-rd("Figure2A_GSE135337_UMAP.csv");d2<-rd("Figure2B_GSE135337_marker_dotplot.csv");p2d<-rd("Figure2C_GSE135337_patient_summary.csv")%>%filter(tissue=="Tumor")
p2a<-ggplot(u2,aes(UMAP_1,UMAP_2,colour=state))+geom_point(size=.42,alpha=.7,stroke=0)+scale_colour_manual(values=pal[c("Macrophage","Other myeloid")])+coord_equal()+labs(title=NULL,x="UMAP 1",y="UMAP 2",colour=NULL)+th()+theme(legend.position="top")
p2b<-ggplot(d2,aes(state,gene,size=pct_positive,colour=mean_expression))+geom_point()+scale_size(range=c(1.3,6),name="Positive cells (%)")+scale_colour_gradientn(colours=c("#E9F0F3","#66A9B3","#17324D"),name="Mean expression")+labs(title=NULL,x=NULL,y=NULL)+th(8.2)+theme(axis.text.x=element_text(angle=20,hjust=1),legend.position="right")
p2c<-ggplot(p2d,aes(patient_id,pct_state_among_myeloid))+geom_col(width=.65,fill=pal[["Macrophage"]])+geom_text(aes(label=paste0("n=",n_state)),vjust=-.35,size=2.85,colour="#34434C")+scale_y_continuous(limits=c(0,93),breaks=c(0,25,50,75),expand=expansion(mult=c(0,.05)))+labs(title="Patient-level macrophage fraction",x="Tumour patient",y="Macrophages among gated myeloid cells (%)")+th(8.2)
p2r<-rd("Figure2D_GSE135337_state_marker_positive_rates.csv")%>%filter(tissue=="Tumor")
p2dplot<-ggplot(p2r,aes(marker,percent,group=sample_id))+geom_line(colour="#C7D0D5",linewidth=.45)+geom_point(aes(colour=marker),size=1.8)+scale_colour_manual(values=c("CD44+"="#315B7D","TREM2+"="#007C91","CD44+TREM2+"="#B45A3C"),guide="none")+scale_y_continuous(limits=c(0,100),breaks=c(0,25,50,75,100))+labs(title="Held-out marker rates within macrophages",x=NULL,y="Positive macrophages (%)")+th(8.2)+theme(axis.text.x=element_text(angle=18,hjust=1))
savefig((p2a|p2b)/(p2c|p2dplot)+plot_layout(heights=c(1.05,.95),widths=c(.95,1.25))+plot_annotation(tag_levels="a")&tagth,"Fig2",183,190)

# Fig 3: discovery pseudobulk and pathway context.
de3<-rd("Figure3A_GSE135337_pseudobulk_edgeR.csv");sig3<-rd("Figure3B_locked_signature_effects.csv");h3<-rd("Figure3C_GSE135337_hallmark_fgsea.csv");genes<-unique(sig3$gene)
de3<-de3%>%mutate(group=case_when(gene%in%genes~"Locked programme",FDR<.05&logFC>0~"Other up",FDR<.05&logFC<0~"Other down",TRUE~"Not significant"),lab=if_else(gene%in%genes&gene%in%c("APOC1","C3","FOLR2","CTSD","C3AR1","FCGR3A"),gene,NA_character_))
p3a<-ggplot(de3,aes(logFC,minus_log10_FDR,colour=group))+geom_point(size=.72,alpha=.75)+geom_hline(yintercept=-log10(.05),linetype=2,linewidth=.35,colour="#7B858B")+geom_vline(xintercept=0,linewidth=.3,colour="#7B858B")+geom_text_repel(aes(label=lab),na.rm=TRUE,size=2.85,family="Arial",max.overlaps=Inf,show.legend=FALSE)+scale_colour_manual(values=c("Locked programme"="#B45A3C","Other up"="#007C91","Other down"="#6F86A0","Not significant"="#D5D9DC"))+labs(title="Paired pseudobulk differential expression",x="Macrophage vs other-myeloid log2 fold change",y=expression(-log[10]*" FDR"),colour=NULL)+th(8)+theme(legend.position="top")
sig3<-sig3%>%mutate(gene=factor(gene,levels=rev(gene)));p3b<-ggplot(sig3,aes(logFC,gene))+geom_vline(xintercept=0,linewidth=.35,colour="#687780")+geom_segment(aes(x=0,xend=logFC,yend=gene),linewidth=.5,colour="#A8B5BC")+geom_point(size=2.1,colour="#B45A3C")+labs(title="Locked 30-gene programme",x="Discovery log2 fold change",y=NULL)+th(7.5)
h3<-h3%>%filter(padj<.1)%>%arrange(desc(abs(NES)))%>%slice_head(n=12)%>%mutate(pathway_label=factor(pathway_label,levels=rev(pathway_label)),direction=if_else(NES>0,"Macrophage","Other myeloid"));p3c<-ggplot(h3,aes(NES,pathway_label,colour=direction,size=-log10(padj)))+geom_vline(xintercept=0,colour="#88939A",linewidth=.3)+geom_point()+scale_colour_manual(values=c("Macrophage"=pal[["Macrophage"]],"Other myeloid"="#7B8790"),name="Enriched in")+scale_size(range=c(1.7,4.4),name=expression(-log[10]*" FDR"))+labs(title="Discovery pathway context",x="Normalized enrichment score",y=NULL)+th(7.6)
p3a<-p3a+labs(x="Macrophage vs other myeloid\nlog2 fold change")+guides(colour=guide_legend(nrow=1,override.aes=list(size=2)))
# Free the top row from the long pathway labels below it.
p3top<-free(((p3a|p3b)+plot_layout(widths=c(1.1,1),guides="collect"))&theme(legend.position="bottom"))
savefig(p3top/p3c+plot_layout(heights=c(1.5,1))+plot_annotation(tag_levels="a")&tagth,"Fig3",183,225)

# Fig 4: independent replication and held-out markers.
u4<-rd("Figure4A_GSE222315_UMAP.csv");pair4<-rd("Figure4B_GSE222315_patient_paired_signature.csv");m4<-rd("Figure4C_GSE222315_heldout_marker_rates.csv");c4<-rd("Figure4D_GSE222315_cluster_scores.csv")%>%filter(is_macrophage_state)
p4a<-ggplot(u4,aes(UMAP_1,UMAP_2,colour=state))+geom_point(size=.22,alpha=.58,stroke=0)+scale_colour_manual(values=pal[c("Macrophage","Other myeloid")])+coord_equal()+labs(title=NULL,x="UMAP 1",y="UMAP 2",colour=NULL)+th(8.5)+theme(legend.position="top")
p4w<-pair4%>%pivot_wider(names_from=state,values_from=signature_score);p4b<-ggplot(p4w,aes(x=1,y=.data[["Other myeloid"]],group=patient_id))+geom_segment(aes(xend=2,yend=Macrophage),colour="#A8B5BC",linewidth=.55)+geom_point(aes(colour="Other myeloid"),size=2)+geom_point(aes(x=2,y=Macrophage,colour="Macrophage"),size=2)+scale_colour_manual(values=pal[c("Other myeloid","Macrophage")])+scale_x_continuous(breaks=1:2,labels=c("Other myeloid","Macrophage"),limits=c(.8,2.2))+labs(title=NULL,x=NULL,y="Median score",colour=NULL)+th(8.3)+theme(legend.position="none")
m4<-m4%>%mutate(marker=factor(marker,levels=c("CD44+","TREM2+","CD44+TREM2+")));p4c<-ggplot(m4,aes(marker,percent,group=patient_id))+geom_line(colour="#CAD1D6",linewidth=.4)+geom_point(aes(colour=marker),size=1.7)+scale_colour_manual(values=c("CD44+"="#315B7D","TREM2+"="#007C91","CD44+TREM2+"="#B45A3C"),guide="none")+labs(title=NULL,x=NULL,y="Positive macrophages (%)")+th(8)+theme(axis.text.x=element_text(angle=15,hjust=1))
p4d<-ggplot(c4,aes(trem2_apoe_c1q_score,discovery_signature_score,size=n_cells))+geom_point(colour=pal[["Macrophage"]],alpha=.85)+scale_size(range=c(2,7),name="Cells in cluster")+labs(title=NULL,x="TREM2/APOE-C1Q score",y="Locked programme score")+th(8)
savefig((p4a|p4b)/(p4c|p4d)+plot_layout(heights=c(1,1))+plot_annotation(tag_levels="a")&tagth,"Fig4",183,178)

# Fig 5: cross-platform boundary and exploratory negative clinical result.
t5<-rd("Figure5A_TCGA_heldout_correlations.csv")%>%mutate(exposure_short=factor(exposure_short,levels=c("Raw programme","Myeloid-adjusted")),outcome=factor(outcome,levels=rev(unique(outcome))))
p5a<-ggplot(t5,aes(outcome,exposure_short,fill=rho))+geom_tile(colour="white",linewidth=.7,width=.92,height=.82)+geom_text(aes(label=sprintf("%.2f",rho)),size=3,family="Arial",colour="#17324D")+scale_fill_gradient2(low="#426B8A",mid="#F6F7F7",high="#B45A3C",midpoint=0,limits=c(-1,1),name=expression("Spearman " * rho))+labs(title=NULL,x=NULL,y=NULL)+th(8.2)+theme(axis.text.x=element_text(angle=20,hjust=1))
s3p<-rd("FigureS3_GSE169379_author_subtype_pairs.csv")%>%select(patient_id,subtype_label,median_signature_score)%>%pivot_wider(names_from=subtype_label,values_from=median_signature_score)%>%pivot_longer(-patient_id,names_to="subtype",values_to="score")
p5b<-ggplot(s3p,aes(subtype,score,group=patient_id))+geom_line(colour="#C7CFD4",linewidth=.45)+geom_point(aes(colour=subtype),size=1.8)+scale_colour_manual(values=pal[c("Inflammatory macrophage","MHC-II macrophage")],guide="none")+labs(title=NULL,subtitle=NULL,x=NULL,y="Programme score")+th(8)+theme(axis.text.x=element_text(angle=12,hjust=1))
cox<-rd("FigureS4_TCGA_exploratory_cox.csv")%>%filter(term=="discovery_signature_score")%>%mutate(term=factor(if_else(grepl("Univariable",model),"Unadjusted","Age + stage adjusted"),levels=c("Unadjusted","Age + stage adjusted")))
p5c<-ggplot(cox,aes(hazard_ratio,term))+geom_vline(xintercept=1,linetype=2,colour="#88939A",linewidth=.35)+geom_errorbarh(aes(xmin=conf_low_95,xmax=conf_high_95),height=.15,colour="#315B7D",linewidth=.7)+geom_point(size=2.85,colour="#B45A3C")+labs(title=NULL,x="Hazard ratio (95% CI)",y=NULL)+th(8)
claim_group <- function(top, bottom, heading, labels, fill, accent) {
  rows <- seq(top - 18, by = -9, length.out = length(labels))
  list(
    annotate("rect", xmin = 2, xmax = 98, ymin = bottom, ymax = top, fill = fill),
    annotate("segment", x = 2, xend = 2, y = bottom, yend = top,
             colour = accent, linewidth = 0.85),
    annotate("text", x = 7, y = top - 7, label = heading, hjust = 0,
             family = "Arial", fontface = "bold", size = 3.3, colour = accent),
    annotate("point", x = 8, y = rows, size = 1.2, colour = accent),
    annotate("text", x = 12, y = rows, label = labels, hjust = 0,
             family = "Arial", size = 2.95, colour = "#263238")
  )
}
p5d <- ggplot() +
  claim_group(
    96, 59, "Supported by transcriptomic data",
    c("Cross-cohort programme replication",
      "Association with the TREM2/APOE-C1Q axis"),
    "#EDF5F5", "#006A7D"
  ) +
  claim_group(
    53, 7, "Questions for further validation",
    c("Malignant identity of epithelial cells",
      "Surface CD44 or cell interactions",
      "Receptor-dependent uptake or causality"),
    "#F4F5F6", "#516069"
  ) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(4, 5, 4, 5))
savefig((p5a|p5b)/(p5c|p5d)+plot_layout(heights=c(.9,1.1),widths=c(1,1.15))+plot_annotation(tag_levels="a")&tagth,"Fig6",183,175)

# Fig S1: sample-level QC.
q<-rd("FigureS1_sample_QC.csv")%>%filter(cohort%in%c("GSE135337","GSE222315"))%>%mutate(sample_label=factor(sample_label,levels=sample_label));ql<-q%>%select(sample_label,cells_input,cells_after_qc,cells_final)%>%pivot_longer(-sample_label,names_to="stage",values_to="cells")%>%mutate(stage=recode(stage,cells_input="Input",cells_after_qc="After QC",cells_final="After doublet handling"))
s1a<-ggplot(ql,aes(sample_label,cells,fill=stage))+geom_col(position=position_dodge(.82),width=.72)+scale_fill_manual(values=c("Input"="#C9D1D6","After QC"="#6E8798","After doublet handling"="#007C91"))+labs(title=NULL,x=NULL,y="Cells",fill=NULL)+th(8)+theme(axis.text.x=element_text(angle=55,hjust=1),legend.position="top")
s1b<-ggplot(q,aes(sample_label,100*expected_doublet_rate))+geom_col(fill="#B45A3C",width=.68)+labs(title=NULL,x=NULL,y="Expected rate (%)")+th(8)+theme(axis.text.x=element_text(angle=55,hjust=1))
s1c<-ggplot(q,aes(sample_label,median_percent_mt_final,colour=cohort,group=cohort))+geom_point(size=2)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")])+labs(title="Mitochondrial transcript fraction",x=NULL,y="Median mitochondrial reads (%)",colour=NULL)+th(8)+theme(axis.text.x=element_text(angle=55,hjust=1),legend.position="top")
savefig((s1a/(s1b|s1c))+plot_annotation(tag_levels="a")&tagth,"FigS1",183,175)

# Fig S2: cohort pathway and patient macrophage share.
h2<-rd("FigureS2_cross_cohort_hallmark.csv")%>%filter(padj<.1)%>%mutate(pathway_label=factor(pathway_label,levels=rev(unique(pathway_label))))
s2a<-ggplot(h2,aes(NES,pathway_label,colour=cohort,shape=significance))+geom_vline(xintercept=0,colour="#88939A",linewidth=.35)+geom_point(size=2)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")])+labs(title="Pathway direction differs between cohorts",x="Normalized enrichment score",y=NULL,colour=NULL,shape=NULL)+th(8)+theme(legend.position="top")
pr<-rd("FigureS2_state_proportions.csv");s2b<-ggplot(pr,aes(cohort,pct_state,colour=cohort))+geom_jitter(width=.08,height=0,size=2,alpha=.82)+stat_summary(fun=median,geom="crossbar",width=.45,colour="#263238",linewidth=.35)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")],guide="none")+labs(title="Patient-level macrophage share",x=NULL,y="Macrophages among myeloid cells (%)")+th(8)
savefig((s2a|s2b)+plot_annotation(tag_levels="a")&tagth,"FigS2",183,135)

# Fig S3: auxiliary author-annotated subtype pairs.
s3<-rd("FigureS3_GSE169379_author_subtype_pairs.csv")%>%select(patient_id,subtype_label,median_signature_score,pct_TREM2_positive,median_APOE_C1Q_lognorm)%>%pivot_longer(cols=c(median_signature_score,pct_TREM2_positive,median_APOE_C1Q_lognorm),names_to="metric",values_to="value")%>%mutate(metric=recode(metric,median_signature_score="Programme score",pct_TREM2_positive="TREM2-positive nuclei (%)",median_APOE_C1Q_lognorm="APOE-C1Q expression"))
s3p<-ggplot(s3,aes(subtype_label,value,group=patient_id))+geom_line(colour="#C5CDD2",linewidth=.45)+geom_point(aes(colour=subtype_label),size=1.8)+scale_colour_manual(values=pal[c("Inflammatory macrophage","MHC-II macrophage")],guide="none")+facet_wrap(~metric,scales="free_y",nrow=1)+labs(title="Author-annotated macrophage subtypes in GSE169379",x=NULL,y="Patient-level summary")+th(8)+theme(axis.text.x=element_text(angle=18,hjust=1))
s3p<-s3p+scale_x_discrete(labels=c("Inflammatory macrophage"="Inflammatory\nmacrophage","MHC-II macrophage"="MHC-II\nmacrophage"))+theme(axis.text.x=element_text(angle=0,hjust=.5),strip.text=element_text(size=8.3))
savefig(s3p,"FigS3",183,110)

# Fig S4: TCGA composition sensitivity and Cox models.
s4<-rd("FigureS4_TCGA_compartment_correlations.csv");s4a<-ggplot(s4,aes(outcome,exposure_short,fill=rho))+geom_tile(colour="white",linewidth=.6)+geom_text(aes(label=sprintf("%.2f",rho)),size=2.85,colour="#17324D")+scale_fill_gradient2(low="#426B8A",mid="#F6F7F7",high="#B45A3C",midpoint=0,limits=c(-1,1),name=expression("Spearman " * rho))+labs(title="Programme associations before/after adjustment",x=NULL,y=NULL)+th(7.8)+theme(axis.text.x=element_text(angle=35,hjust=1))
savefig((s4a|p5c)+plot_annotation(tag_levels="a")&tagth,"FigS4",183,130)

# Fig S5: locked-gene effect consistency.
s5<-rd("FigureS5_locked_signature_cross_cohort_effects.csv");s5a<-ggplot(s5,aes(discovery_logFC,replication_logFC,colour=replication_status))+geom_hline(yintercept=0,colour="#9AA4AA",linewidth=.35)+geom_vline(xintercept=0,colour="#9AA4AA",linewidth=.35)+geom_abline(slope=1,intercept=0,colour="#CCD2D6",linetype=2,linewidth=.4)+geom_point(size=2)+geom_text_repel(aes(label=gene),size=2.85,family="Arial",max.overlaps=20,show.legend=FALSE)+scale_colour_manual(values=c("FDR < 0.05"="#007C91","FDR >= 0.05"="#B5BDC2"),name="Replication FDR")+labs(title="Locked-programme gene effects",x="Discovery log2 fold change",y="Replication log2 fold change")+th(8)+theme(legend.position="top")
s5b<-ggplot(s5,aes(discovery_logFC,replication_logFC,colour=replication_status))+geom_hline(yintercept=0,colour="#9AA4AA",linewidth=.35)+geom_vline(xintercept=0,colour="#9AA4AA",linewidth=.35)+geom_point(size=2)+geom_smooth(method="lm",se=FALSE,colour="#B45A3C",linewidth=.5)+scale_colour_manual(values=c("FDR < 0.05"="#007C91","FDR >= 0.05"="#B5BDC2"),guide="none")+labs(title="Effect direction across cohorts",x="Discovery log2 fold change",y="Replication log2 fold change")+th(8)
savefig((s5a|s5b)+plot_annotation(tag_levels="a")&tagth,"FigS5",183,125)

# Fig S6: macrophage internal axis, threshold robustness and candidate effects.
s6a<-rd("FigureS6A_internal_programme_patient_pairs.csv")%>%pivot_wider(names_from=axis_group,values_from=programme_score)
s6p<-ggplot(s6a,aes(x=1,y=.data[["Axis-low"]],group=patient_id))+geom_segment(aes(xend=2,yend=.data[["Axis-high"]]),colour="#C3CCD1",linewidth=.5)+geom_point(aes(colour=cohort),size=1.8)+geom_point(aes(x=2,y=.data[["Axis-high"]],colour=cohort),size=1.8)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")])+scale_x_continuous(breaks=1:2,labels=c("Axis-\nlow","Axis-\nhigh"))+facet_wrap(~cohort,scales="free_y")+labs(title=NULL,x=NULL,y="Programme score",colour=NULL)+th(8)+theme(legend.position="none",axis.text.x=element_text(size=8),panel.spacing.x=unit(.55,"lines"))
s6b<-rd("FigureS6B_internal_continuous_correlations.csv")%>%filter(outcome=="Locked compartment programme");s6q<-ggplot(s6b,aes(cohort,rho,colour=cohort))+geom_hline(yintercept=0,colour="#89949A",linewidth=.35)+geom_jitter(width=.06,height=0,size=2)+stat_summary(fun=median,geom="crossbar",width=.48,colour="#263238",linewidth=.35)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")],guide="none")+labs(title=NULL,x=NULL,y="Spearman correlation")+th(8)
s6c<-rd("FigureS6C_internal_threshold_sensitivity.csv")%>%filter(outcome=="Locked compartment programme");s6r<-ggplot(s6c,aes(threshold_label,median_paired_delta,colour=cohort,group=cohort))+geom_hline(yintercept=0,colour="#89949A",linewidth=.35)+geom_line(linewidth=.5)+geom_point(size=2)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")])+labs(title=NULL,x="Axis-high definition",y="Median paired difference",colour=NULL)+th(8)+theme(legend.position="top")
s6d<-rd("FigureS6D_internal_candidate_effects.csv");s6e<-ggplot(s6d,aes(logFC,gene,colour=cohort,group=gene))+geom_vline(xintercept=0,colour="#89949A",linewidth=.35)+geom_line(colour="#C7CFD4",linewidth=.45)+geom_point(size=2.2)+scale_colour_manual(values=pal[c("GSE135337","GSE222315")])+labs(title=NULL,x="Axis-high vs axis-low log2 fold change",y=NULL,colour=NULL)+th(7.8)+theme(legend.position="top")
savefig(((s6p|s6q)/(s6r|s6e))+plot_annotation(tag_levels="a")&tagth,"FigS6",183,175)

message("Created Figures 2-4, 6 and Supplementary Figures S1-S6. Run submission_figures_R.R for Figures 1, 5 and S7.")
