library(data.table)
library(ggplot2)
setDTthreads(1)
out <- 'analyses/primary_cv'
state <- readRDS(file.path(out, 'analysis_state.rds'))
people <- fread('pheno1033_prs.saige.tca.ped')
setorder(people, Sample_ID)
pred <- state$point$predictions
stopifnot(nrow(people)==dim(pred)[1], !anyNA(pred[,,,'global']))
grid <- seq(0, 1, length.out=501)
curves <- list()
for (pop in c('all_global','Long_global')) {
  keep <- if (pop=='all_global') rep(TRUE,nrow(people)) else people$Pheno!='Short'
  y <- people$SL[keep]-1
  for (mod in dimnames(pred)[[3]]) for (i in seq_len(dim(pred)[2])) {
    s <- pred[keep,i,mod,'global']
    roc <- pROC::roc(y,s,levels=c(0,1),direction='<',quiet=TRUE)
    pr <- PRROC::pr.curve(scores.class0=s[y==1],scores.class1=s[y==0],curve=TRUE)
    ref <- state$point$metrics[population==pop & model==mod & repetition==i]
    stopifnot(nrow(ref)==1, abs(as.numeric(roc$auc)-ref$AUROC)<1e-10, abs(pr$auc.integral-ref$AUPRC)<1e-10)
    # At a repeated x value use the upper ROC envelope and average precision values.
    curves[[length(curves)+1L]] <- data.table(pop,mod,i,x=grid,
      roc=approx(1-roc$specificities,roc$sensitivities,grid,ties=max,rule=2)$y,
      pr=approx(pr$curve[,1],pr$curve[,2],grid,ties=mean,rule=2)$y)
  }
}
avg <- rbindlist(curves)[,.(roc=mean(roc),pr=mean(pr)),by=.(pop,mod,x)]
avg <- melt(avg,id.vars=c('pop','mod','x'),variable.name='metric',value.name='y')
avg[,pop:=factor(pop,levels=c('all_global','Long_global'),labels=c('B   All HSCR','C   L-HSCR/TCA'))]
avg[,metric:=factor(metric,levels=c('roc','pr'),labels=c('ROC','Precision–recall'))]
avg[,mod:=factor(mod,levels=c('common','pooled','pathways'),labels=c('Common + PCs','+ pooled burden','+ four pathways'))]
ref <- unique(avg[,.(pop,metric)])
ref[, x0:=0]
ref[,positive_fraction:=ifelse(pop=='B   All HSCR',540/1033,97/590)]
g <- ggplot(avg,aes(x,y,colour=mod,linetype=mod))+
  geom_segment(data=ref[metric=='ROC'],aes(x=x0,xend=1,y=0,yend=1),inherit.aes=FALSE,colour='grey65',linetype=3)+
  geom_segment(data=ref[metric!='ROC'],aes(x=0,xend=1,y=positive_fraction,yend=positive_fraction),inherit.aes=FALSE,colour='grey65',linetype=3)+
  geom_line(linewidth=.65)+facet_grid(pop~metric)+coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE)+
  scale_colour_manual(values=c('#25639A','#56804C','#BA453D'))+
  scale_linetype_manual(values=c('solid','longdash','solid'))+
  labs(x='False-positive rate (ROC)  /  Recall (precision–recall)',y='Sensitivity (ROC)  /  Precision (precision–recall)',
       colour=NULL,linetype=NULL,
       caption='Curves average ten repetitions of held-out global predictions. Dotted lines mark chance ROC performance and the case fraction.')+
  theme_classic(base_size=11)+theme(legend.position='bottom',panel.spacing.x=grid::unit(1.6,'lines'),panel.spacing.y=grid::unit(.9,'lines'),plot.caption=element_text(size=8))
ggsave(file.path(out,'Figures2B_2C_CV.pdf'),g,width=8.5,height=6.0)
