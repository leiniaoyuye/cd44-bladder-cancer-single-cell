# Figure contract: Fig1 maps cohort roles and the evidence boundary; Fig5 shows
# patient-paired CD44 RNA distributions; FigS7 shows the other-lineage context.
# The two quantitative grids use the same tumour-only source summaries and
# retain low-cell-count records as hollow descriptive observations.
# Export contract: Arial, lowercase panels, editable PDF/SVG, LZW TIFF 600 dpi.
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(tidyr);library(patchwork)})
args<-commandArgs(trailingOnly=TRUE)
src<-Sys.getenv('CD44_SOURCE_DIR',if(length(args)>0)args[1] else 'source_data')
out<-Sys.getenv('CD44_FIGURE_OUT',if(length(args)>1)args[2] else 'results/submission_figures')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rd<-function(f)read.csv(file.path(src,f),check.names=FALSE,stringsAsFactors=FALSE)
blue<-'#315B7D';orange<-'#B45A3C';ink<-'#263238';grey<-'#747F87'
savefig<-function(p,n,w,h){
 f<-file.path(out,n)
 svglite::svglite(paste0(f,'.svg'),width=w/25.4,height=h/25.4);print(p);dev.off()
 cairo_pdf(paste0(f,'.pdf'),width=w/25.4,height=h/25.4,family='Arial');print(p);dev.off()
 ragg::agg_tiff(paste0(f,'.tiff'),width=w,height=h,units='mm',res=600,compression='lzw',background='white');print(p);dev.off()
 ragg::agg_png(paste0(f,'_preview.png'),width=w,height=h,units='mm',res=180,background='white');print(p);dev.off()
}
base_theme<-theme_classic(base_size=9,base_family='Arial')+
 theme(axis.text=element_text(size=8,colour=ink),axis.title=element_text(size=8.5,colour=ink),
       axis.line=element_line(linewidth=.35,colour=ink),axis.ticks=element_line(linewidth=.3,colour=ink),
       strip.background=element_blank(),strip.text=element_text(face='bold',size=9,colour=ink),
       plot.title=element_blank(),legend.title=element_blank(),legend.text=element_text(size=8),
       plot.margin=margin(7,7,7,7))
tags<-theme(plot.tag=element_text(size=11,face='bold',family='Arial',colour=ink),plot.tag.position=c(0,1),plot.tag.location='plot')

# Study design: descriptive schematic; no statistical quantities are inferred.
p<-ggplot()+coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE,clip='off')+theme_void(base_family='Arial')+theme(plot.margin=margin(5,6,5,6))
box<-function(p,x,y,w,h,head,body,fill='#EEF3F6',border=blue){
 p+annotate('rect',xmin=x,xmax=x+w,ymin=y,ymax=y+h,fill=fill,colour=border,linewidth=.45)+
   annotate('text',x=x+.015,y=y+h-.025,label=head,hjust=0,vjust=1,size=3.15,fontface='bold',family='Arial',colour=border)+
   annotate('text',x=x+.015,y=y+h-.075,label=body,hjust=0,vjust=1,size=3.0,lineheight=1.2,family='Arial',colour=ink)
}
p<-box(p,.01,.765,.475,.225,'GSE135337  Discovery scRNA-seq',
 '7 tumours and 1 adjacent sample\n35,044 tumour cells; 5,744 adjacent cells\n652 myeloid cells; 293 macrophages\nTumour and adjacent tissue kept separate')
p<-box(p,.515,.765,.475,.225,'GSE222315  Replication scRNA-seq',
 '9 tumours; 69,951 cells\n6,022 myeloid cells; 3,301 macrophages\nIndependent lineage annotation\nDiscovery programme applied unchanged')
p<-p+annotate('segment',x=.2475,xend=.2475,y=.752,yend=.698,linewidth=.5,colour=grey,arrow=grid::arrow(length=unit(1.7,'mm'),type='closed'))+
 annotate('segment',x=.7525,xend=.7525,y=.752,yend=.698,linewidth=.5,colour=grey,arrow=grid::arrow(length=unit(1.7,'mm'),type='closed'))
p<-box(p,.01,.385,.475,.3,'a  Macrophage programme',
 'Discovery-derived 30-gene compartment set\nPatient-level replication across 9 patients\nWithin-macrophage TREM2/APOE-C1Q axis\nProgramme excludes axis and gating genes\nPatient summaries and paired pseudobulk',fill='#EEF5F5',border='#007C91')
p<-box(p,.515,.385,.475,.3,'b  Complementary CD44 analysis',
 'Tumour-tissue epithelial cells and macrophages\nRNA detection fraction and mean expression\nPaired patients: 5 discovery; 9 replication\nOther lineages and cell-count sensitivities\nEpithelial malignancy not independently tested',fill='#F7F0EA',border=orange)
p<-p+annotate('text',x=.01,y=.34,label='Auxiliary assessment of the macrophage programme',hjust=0,size=3.15,fontface='bold',family='Arial',colour=ink)
p<-box(p,.01,.10,.475,.205,'GSE169379  Auxiliary snRNA-seq',
 '25 MIBC patients; 67,988 nuclei\n1,765 author-annotated myeloid nuclei\nSubtype comparisons; low TREM2 capture',fill='#F5F5F5',border=grey)
p<-box(p,.515,.10,.475,.205,'TCGA-BLCA  Bulk association',
 '407 primary tumours\nRaw and broad-myeloid-adjusted associations\nExploratory overall-survival analysis',fill='#F5F5F5',border=grey)
p<-p+annotate('text',x=.5,y=.04,label='RNA evidence does not establish surface CD44, receptor-dependent uptake or cell selectivity.',hjust=.5,size=2.85,family='Arial',colour=ink)
savefig(p,'Fig1',183,158)

# Matched tumour-only summaries; counts and exclusion flags are source values.
pairs<-rd('Figure5_tumour_epithelial_macrophage_pairs.csv')%>%filter(tissue=='Tumor')
tests<-rd('FigureS7C_macrophage_vs_lineage_CD44_tests.csv')
focus<-function(co,metric){
 d<-pairs%>%filter(dataset==co)%>%arrange(patient_id)%>%mutate(y=rev(seq_len(n())),
        eligible=as.logical(primary_eligible),counts=paste0(format(n_cells_epithelial,big.mark=',',trim=TRUE),' / ',format(n_cells_macrophage,big.mark=',',trim=TRUE)))
 xmax<-if(metric=='cd44_positive_fraction')1 else 2.25
 v<-tests%>%filter(dataset==co,comparison=='Epithelial',outcome==metric)
 stopifnot(nrow(v)==1)
 ds<-d%>%transmute(y,eligible,ep=.data[[paste0(metric,'_epithelial')]],mac=.data[[paste0(metric,'_macrophage')]],counts)
 ds$co<-co
 long<-ds%>%pivot_longer(c(ep,mac),names_to='compartment',values_to='value')%>%mutate(compartment=recode(compartment,ep='Epithelial',mac='Macrophage'))
 ggplot(ds,aes(y=y))+
   geom_segment(aes(x=ep,xend=mac,yend=y,linetype=eligible),colour='#A8AFB4',linewidth=.5)+
   geom_point(data=long,aes(x=value,shape=compartment,colour=compartment,fill=ifelse(eligible,compartment,'Descriptive')),size=2.2,stroke=.7)+
   geom_text(aes(x=xmax*1.075,label=counts),hjust=0,size=2.85,family='Arial',colour=ink)+
   annotate('text',x=xmax*1.075,y=max(ds$y)+1.05,label='n E / n M',hjust=0,size=2.85,family='Arial',colour=grey)+
   annotate('text',x=0,y=max(ds$y)+1.25,label=sprintf('n=%d; P=%.3f\nBH-FDR=%.3f',v$n_patients,v$p,v$BH_FDR_full_lineage_family),hjust=0,vjust=1,size=2.85,family='Arial',colour=ink,lineheight=1.05)+
   scale_colour_manual(values=c(Epithelial=blue,Macrophage=orange),name=NULL,guide=guide_legend(override.aes=list(shape=c(21,22),fill=c(blue,orange)),nrow=1))+
   scale_fill_manual(values=c(Epithelial=blue,Macrophage=orange,Descriptive='white'),guide='none')+
   scale_shape_manual(values=c(Epithelial=21,Macrophage=22),guide='none')+
   scale_linetype_manual(values=c('TRUE'='solid','FALSE'='dashed'),guide='none')+
   scale_y_continuous(breaks=ds$y,labels=d$patient_id,limits=c(.5,max(ds$y)+1.7),expand=c(0,0))+
   scale_x_continuous(breaks=if(xmax==1)c(0,.5,1) else c(0,1,2),labels=if(xmax==1)function(x)paste0(100*x,'%') else waiver(),expand=c(0,0))+
   coord_cartesian(xlim=c(-.035*xmax,1.02*xmax),clip='off')+facet_wrap(~co)+
   labs(x=if(xmax==1)'Cells with detected\nCD44 transcripts' else 'Mean log-normalised CD44\n(including zero values)',y=NULL)+
   base_theme+theme(axis.ticks.y=element_blank(),plot.margin=margin(3,24,3,2,unit='mm'),panel.grid.major.x=element_line(colour='#E4E7E9',linewidth=.25),legend.position='bottom')
}
p5<-(focus('GSE135337','cd44_positive_fraction')|focus('GSE222315','cd44_positive_fraction'))/
     (focus('GSE135337','cd44_mean_all')|focus('GSE222315','cd44_mean_all'))+
     plot_layout(guides='collect')+plot_annotation(tag_levels='a')&tags&theme(legend.position='bottom')
savefig(p5,'Fig5',183,182)

linorder<-c('Epithelial','Macrophage','Other myeloid','Stromal/mesenchymal','Endothelial','T/NK','B/plasma')
lineage<-rd('FigureS7A_patient_lineage_CD44_summary.csv')%>%filter(tissue=='Tumor')%>%mutate(lineage=factor(lineage,levels=linorder))
context<-function(co){
 d<-lineage%>%filter(dataset==co)%>%arrange(lineage,patient_id)%>%group_by(lineage)%>%mutate(x=as.integer(lineage)+(seq_len(n())-(n()+1)/2)*.045)%>%ungroup()%>%mutate(group=ifelse(lineage=='Epithelial','Epithelial',ifelse(lineage=='Macrophage','Macrophage','Other')),fillgroup=ifelse(n_cells>=5,group,'Descriptive'))
 d$co<-co
 med<-d%>%filter(n_cells>=5)%>%group_by(lineage)%>%summarise(frac=median(cd44_positive_fraction),.groups='drop')%>%mutate(x=as.integer(lineage))
 missing<-data.frame(x=which(!linorder%in%as.character(d$lineage)))
 p<-ggplot(d,aes(x,cd44_positive_fraction))+
 geom_point(aes(colour=group,fill=fillgroup,shape=group),size=2,stroke=.55)+
 geom_segment(data=med,aes(x=x-.23,xend=x+.23,y=frac,yend=frac),inherit.aes=FALSE,colour=ink,linewidth=.65)+
 scale_colour_manual(values=c(Epithelial=blue,Macrophage=orange,Other=grey),guide='none')+
 scale_fill_manual(values=c(Epithelial=blue,Macrophage=orange,Other=grey,Descriptive='white'),guide='none')+
 scale_shape_manual(values=c(Epithelial=21,Macrophage=22,Other=21),guide='none')+
 scale_x_continuous(breaks=1:7,labels=c('Epithelial','Macrophage','Other myeloid','Stromal','Endothelial','T/NK','B/plasma'),limits=c(.55,7.45))+
 scale_y_continuous(breaks=seq(0,1,.25),labels=function(x)paste0(100*x,'%'),limits=c(-.03,1.06))+
 facet_wrap(~co)+labs(x=NULL,y='Cells with detected CD44 transcripts')+base_theme+
 theme(axis.text.x=element_text(angle=35,hjust=1),panel.grid.major.y=element_line(colour='#E4E7E9',linewidth=.25))
 if(nrow(missing)>0)p<-p+geom_text(data=missing,aes(x=x,y=.04,label='No assigned\ncells'),inherit.aes=FALSE,size=2.85,family='Arial',colour=grey)
 p
}
savefig((context('GSE135337')|context('GSE222315'))+plot_annotation(tag_levels='a')&tags,'FigS7',183,105)
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
