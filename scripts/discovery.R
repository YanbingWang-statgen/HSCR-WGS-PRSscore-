suppressPackageStartupMessages({library(data.table);library(ggplot2)})
source('scripts/scoring.R')
out <- 'analyses/discovery_summary'
ph <- fread('pheno1033_prs.saige.tca.ped')
d <- fread('analyses/gene_ablation/gene_burdens.tsv')[match(ph$Sample_ID, Sample_ID)]
stopifnot(nrow(d)==1033,!anyDuplicated(d$Sample_ID),all(ph$SL-1==d$y),all(as.character(d$Sample_ID)==as.character(ph$Sample_ID)),sum(d$EDNRB_deletion)==3)
w <- trained_weights()
bur <- as.matrix(d[,paste0('pathway_',names(w)),with=FALSE]);colnames(bur)<-names(w)
sc <- sweep(sweep(bur,2,colMeans(bur),'-'),2,w/2,'*')
legacy_sc <- sweep(sweep(bur,2,colMeans(bur),'-'),2,historical_scales/2,'*')
archive <- fread('all1033wgs.prs.csv')[match(d$Sample_ID, Sample_ID)]
stopifnot(max(abs(rowSums(legacy_sc)-archive$rarePRS.SLC4))<1e-10)
d[,rare := rowSums(sc)]
cols <- function(a)setdiff(names(a),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))
a<-fread('comvar.SLC.raw');b<-fread('common.var.new/4_96509169/rs6532569.raw');a<-merge(a[,c('IID',cols(a)),with=FALSE],b[,c('IID',cols(b)),with=FALSE],by='IID')
a<-a[match(d$Sample_ID,IID)];stopifnot(all(as.character(a$IID)==as.character(d$Sample_ID)));v<-cols(a)
g<-as.matrix(a[,..v]);p<-colSums(g,na.rm=TRUE)/(2*nrow(g))
for(j in seq_along(v))g[is.na(g[,j]),j]<-p[j]
d[,common:=drop(sweep(g,2,2*p,'-')%*%s8_beta(v)/2)]
for(path in names(w))d[,(paste0('score_',path)):=sc[,path]]
get_tests<-function(dat,score,pairs) rbindlist(lapply(pairs,function(pair){
  a<-dat[group==pair[1]][[score]];b<-dat[group==pair[2]][[score]]
  test<-wilcox.test(a,b,exact=FALSE,correct=TRUE)
  data.table(score=score,group1=pair[1],group2=pair[2],n1=length(a),n2=length(b),mean1=mean(a),mean2=mean(b),median1=median(a),median2=median(b),W=unname(test$statistic),p=test$p.value)
}))
pairs<-combn(c('Control','Short','Long'),2,simplify=FALSE)
tests<-rbindlist(lapply(c('common','rare'),function(s)get_tests(d,s,pairs)))
tests[,p_holm:=p.adjust(p,'holm'),by=score];fwrite(tests,file.path(out,'Figure2A_subtype_tests.tsv'),sep='\t')
strata_labels<-c(Control='Controls',Short='S-HSCR',Long='L-HSCR/TCA')
long<-melt(d[,.(group,common,rare)],id.vars='group',variable.name='component',value.name='score')
long[,group:=factor(group,levels=names(strata_labels),labels=strata_labels)]
long[,component:=factor(component,levels=c('common','rare'),labels=c('Common PRS','Rare PRS'))]
means<-long[,.(mean_score=mean(score)),by=.(component,group)]
box<-ggplot(long,aes(group,score,colour=group))+
  geom_boxplot(outlier.alpha=.42,width=.6)+
  geom_segment(data=means,aes(x=as.numeric(group)-.36,xend=as.numeric(group)+.36,
               y=mean_score,yend=mean_score),linetype='dashed',linewidth=.7)+
  facet_wrap(~component,scales='free_y')+
  scale_colour_manual(values=c('Controls'='#AE3A31','S-HSCR'='#25639A','L-HSCR/TCA'='#23805C'))+
  labs(x=NULL,y='Polygenic risk score',caption='Dashed lines show group means.')+
  theme_classic(base_size=11)+theme(legend.position='none')
ggsave(file.path(out,'Figure2A.pdf'),box,width=6.2,height=3.5)
effect<-modelcomp<-single<-list()
for(pop in c('all','Short','Long')){
  z<-if(pop=='all')copy(d)else copy(d[group%chin%c('Control',pop)])
  for(path in names(w)){
    z[,burden:=get(paste0('pathway_',path))]
    for(adjust in c(FALSE,TRUE)){
      mod<-glm(reformulate(c('PC1','PC2',if(adjust)'common','burden'),'y'),data=z,family=binomial())
      ci<-suppressMessages(confint(mod,'burden'));co<-coef(summary(mod))['burden',]
      rr<-data.table(subset=pop,pathway=path,n=nrow(z),adjusted_for_common=adjust,beta=co[1],SE=co[2],beta_lower=ci[1],beta_upper=ci[2],OR=exp(co[1]),OR_lower=exp(ci[1]),OR_upper=exp(ci[2]),p_wald=co[4],p_LRT=anova(update(mod,.~.-burden),mod,test='LRT')$'Pr(>Chi)'[2],case_carriers=sum(z$y==1&z$burden>0),control_carriers=sum(z$y==0&z$burden>0),full_rank=mod$rank==length(coef(mod)),converged=mod$converged)
      effect[[length(effect)+1]]<-rr
    }
  }
  for(paths in list(c('RET','EDNRB'),c('RET','EDNRB','TF'),names(w)))for(adjust in c(FALSE,TRUE))for(mode in c('separate_terms','weighted_sum')){
    scorecols<-paste0('score_',paths);z[,weighted_sum:=rowSums(.SD),.SDcols=scorecols]
    f<-reformulate(c('PC1','PC2',if(adjust)'common',if(mode=='weighted_sum')'weighted_sum' else scorecols),'y')
    mod<-glm(f,z,family=binomial())
    modelcomp[[length(modelcomp)+1]]<-data.table(subset=pop,pathways=paste(paths,collapse='+'),mode=mode,common_adjusted=adjust,n=nrow(z),parameters=length(coef(mod)),AIC=AIC(mod),BIC=BIC(mod))
  }
}
ef<-rbindlist(effect);ef[,p_wald_bonferroni:=p.adjust(p_wald,'bonferroni'),by=.(subset,adjusted_for_common)]
ef[,p_LRT_bonferroni:=p.adjust(p_LRT,'bonferroni'),by=.(subset,adjusted_for_common)]
fwrite(ef,file.path(out,'Discovery_pathway_effects.tsv'),sep='\t');fwrite(rbindlist(modelcomp),file.path(out,'AIC_BIC_models.tsv'),sep='\t')
out<-'analyses/stratification'; counts<-contrasts<-cuts<-list()
for(pop in c('all_discovery','Long_TCA_controls')){
 z<-if(pop=='all_discovery')copy(d)else copy(d[group!='Short'])
 x<-round(z$common,12); br<-quantile(x,c(.25,.5,.75));stopifnot(length(unique(br))==3)
 cuts[[pop]]<-data.table(population=pop,percentile=c(25,50,75),cutpoint=as.numeric(br))
 for(kind in c('Common PRS','Rare carrier status')){
   group<-if(kind=='Common PRS') cut(x,c(-Inf,br,Inf),labels=paste0('Q',1:4)) else factor(ifelse(z$pooled_burden>0,'Carrier','Noncarrier'),levels=c('Noncarrier','Carrier'))
   if(kind=='Common PRS')group<-relevel(group,'Q2')
   index<-data.table(group,y=z$y);counts[[length(counts)+1]]<-index[,.(n=.N,cases=sum(y),controls=sum(1-y)),by=group][, `:=`(population=pop,score=kind)]
   mod<-glm(y~group,data=index,family=binomial());ci<-suppressMessages(confint(mod));co<-coef(summary(mod))
   contrasts[[length(contrasts)+1]]<-data.table(population=pop,score=kind,group=levels(group),OR=c(1,exp(co[-1,1])),lower=c(1,exp(ci[-1,1])),upper=c(1,exp(ci[-1,2])),p_wald=c(NA,co[-1,4]),p_global=anova(update(mod,.~1),mod,test='LRT')$'Pr(>Chi)'[2])
 }
}
cc<-rbindlist(counts);ef<-rbindlist(contrasts);cc[,group:=as.character(group)]
fwrite(cc,file.path(out,'group_counts.tsv'),sep='\t');fwrite(ef,file.path(out,'effect_estimates.tsv'),sep='\t');fwrite(rbindlist(cuts),file.path(out,'cutpoints.tsv'),sep='\t')
plotdata<-ef[population=='Long_TCA_controls'];stopifnot(abs(plotdata[group=='Carrier',OR]-1.910738766189)<1e-8)
plotdata[,group:=factor(group,levels=c('Q1','Q2','Q3','Q4','Noncarrier','Carrier'))]
fig<-ggplot(plotdata,aes(group,OR,color=score))+geom_hline(yintercept=1,linetype=2,color='grey55')+geom_errorbar(aes(ymin=lower,ymax=upper),width=.14)+geom_point(size=2.4)+facet_grid(.~score,scales='free_x',space='free_x')+scale_y_log10()+scale_color_manual(values=c('#218C83','#8747B4'))+labs(x=NULL,y='Odds ratio (95% CI)',title='L-HSCR/TCA cases and controls',caption='97 cases and 493 controls. Reference groups are Q2 and noncarriers.')+theme_bw(base_size=11)+theme(legend.position='none')
ggsave(file.path(out,'Figure2D_revised.pdf'),fig,width=7.5,height=4.2);ggsave(file.path(out,'Figure2D_revised.png'),fig,width=7.5,height=4.2,dpi=220)
print(tests[,.(score,group1,group2,p,p_holm)]);print(plotdata)
