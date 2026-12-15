suppressPackageStartupMessages({library(data.table);library(pROC)})
# Supplement existing paired difference tables without rerunning or selecting
# models. Run from the project root after either main analysis is rerun.
centered_test <- function(d0,ds){
  stopifnot(length(ds)>=1000,all(is.finite(ds)),is.finite(d0))
  B<-length(ds);ee<-ds-d0
  nl<-sum(ee<=d0);nu<-sum(ee>=d0);k<-min(nl,nu)
  c(P=min(1,2*(k+1)/(B+1)),MCSE=2*sqrt((k/B)*(1-k/B)/B),B=B,smaller_tail_count=k)
}
assert_basic_ci <- function(d0,ds,lo,hi){
  qs<-quantile(ds,c(.025,.975));expected<-c(max(-1,2*d0-qs[2]),min(1,2*d0-qs[1]))
  stopifnot(max(abs(expected-c(lo,hi)))<1e-10)
}
append_block<-function(file,lines){
  old<-readLines(file,warn=FALSE)
  marker<-'PAIRED MODEL P VALUES - ADDED 8 NOVEMBER 2026'
  start<-which(old==marker);if(length(start))old<-old[seq_len(start[1]-1)]
  writeLines(c(old,'',marker,lines),file,useBytes=TRUE)
}

cvdir<-'analyses/primary_cv';tdir<-'analyses/training_transfer'
cs<-readRDS(file.path(cvdir,'analysis_state.rds'))
ts<-readRDS(file.path(tdir,'analysis_state.rds'))
stopifnot(all(tools::md5sum(names(cs$input_hashes))==cs$input_hashes),all(tools::md5sum(names(ts$input_hashes))==ts$input_hashes))
stopifnot(length(cs$bootstrap)==1000,length(ts$bootstrap)==1000)
stopifnot(!any(vapply(cs$bootstrap,function(x)!is.null(x$error),logical(1))),!any(vapply(ts$bootstrap,function(x)!is.null(x$error),logical(1))))
ids<-vapply(cs$bootstrap,`[[`,integer(1),'id');stopifnot(!anyDuplicated(ids),setequal(ids,1:1000))

cv<-fread(file.path(cvdir,'paired_model_differences.tsv'))
pt<-cs$point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)]
bp<-rbindlist(lapply(cs$bootstrap,function(z)copy(z$summary)[,bootstrap:=z$id]))
for(i in seq_len(nrow(cv))){
  row<-cv[i];cp<-strsplit(row$comparison,' minus ',fixed=TRUE)[[1]]
  a<-bp[population==row$population & model==cp[1]];b<-bp[population==row$population & model==cp[2]];b<-b[match(a$bootstrap,bootstrap)]
  stopifnot(nrow(a)==1000,nrow(b)==1000,identical(a$bootstrap,b$bootstrap))
  d0<-pt[population==row$population & model==cp[1]][[row$metric]]-pt[population==row$population & model==cp[2]][[row$metric]]
  stopifnot(abs(d0-row$delta)<1e-12);ds<-a[[row$metric]]-b[[row$metric]]
  assert_basic_ci(d0,ds,row$CI_basic_lower,row$CI_basic_upper)
  z<-centered_test(d0,ds)
  cv[i,`:=`(P_bootstrap_centered_2s=z['P'],P_bootstrap_MCSE_approx=z['MCSE'],P_bootstrap_smaller_tail_count=as.integer(z['smaller_tail_count']))]
}
cv[,P_bootstrap_Holm_all18:=p.adjust(P_bootstrap_centered_2s,'holm')]
cv[,P_method:='approximate centered equal-tail bootstrap; inversion of basic CI; +1 tail correction; two-sided']
stopifnot(all((cv$P_bootstrap_centered_2s<.05)==(cv$CI_basic_lower>0|cv$CI_basic_upper<0)))
fwrite(cv,file.path(cvdir,'paired_model_differences.tsv'),sep='\t')

td<-fread(file.path(tdir,'model_differences.tsv'));tp<-ts$point$metrics
for(i in seq_len(nrow(td))){
  row<-td[i];cp<-strsplit(row$comparison,' minus ',fixed=TRUE)[[1]]
  ia<-which(tp$common_set==row$common_set & tp$PC_policy==row$PC_policy & tp$population==row$population & tp$model==cp[1])
  ib<-which(tp$common_set==row$common_set & tp$PC_policy==row$PC_policy & tp$population==row$population & tp$model==cp[2])
  stopifnot(length(ia)==1,length(ib)==1)
  for(met in c('AUROC','AUPRC')){
    d0<-tp[[met]][ia]-tp[[met]][ib]
    stopifnot(abs(d0-row[[paste0(met,'_delta')]])<1e-12)
    ds<-vapply(ts$bootstrap,function(z){
      stopifnot(identical(z$metrics[,.(common_set,PC_policy,model,population)],tp[,.(common_set,PC_policy,model,population)]))
      z$metrics[[met]][ia]-z$metrics[[met]][ib]
    },numeric(1))
    assert_basic_ci(d0,ds,row[[paste0(met,'_basic_lower')]],row[[paste0(met,'_basic_upper')]])
    z<-centered_test(d0,ds)
    td[i,(paste0(met,c('_P_bootstrap_centered_2s','_P_bootstrap_MCSE_approx','_P_bootstrap_smaller_tail_count'))):=list(z['P'],z['MCSE'],as.integer(z['smaller_tail_count']))]
  }
}
pv<-c(td$AUROC_P_bootstrap_centered_2s,td$AUPRC_P_bootstrap_centered_2s)
pa<-p.adjust(pv,'holm');nr<-nrow(td)
td[,`:=`(AUROC_P_bootstrap_Holm_all48=pa[seq_len(nr)],AUPRC_P_bootstrap_Holm_all48=pa[nr+seq_len(nr)])]

# Supplementary AUROC test conditional on the already fitted training models.
ph<-fread('pheno1033_prs.saige.tca.ped');ph<-ph[match(ts$discovery_ids,Sample_ID)]
stopifnot(identical(as.character(ph$Sample_ID),as.character(ts$discovery_ids)))
y<-as.integer(ph$SL-1)
for(i in seq_len(nrow(td))){
  row<-td[i];cp<-strsplit(row$comparison,' minus ',fixed=TRUE)[[1]]
  ii<-if(row$population=='all_discovery')seq_len(nrow(ph))else which(ph$Pheno!='Short')
  pp<-lapply(cp,function(m)ts$point$predictions[[paste(row$common_set,row$PC_policy,m,sep=':')]][ii])
  rocs<-lapply(pp,function(p)pROC::roc(y[ii],p,levels=c(0,1),direction='<',quiet=TRUE))
  test<-pROC::roc.test(rocs[[1]],rocs[[2]],paired=TRUE,method='delong',alternative='two.sided')
  d0<-as.numeric(pROC::auc(rocs[[1]])-pROC::auc(rocs[[2]]));stopifnot(abs(d0-row$AUROC_delta)<1e-12)
  vv<-as.numeric(pROC::var(rocs[[1]],method='delong')+pROC::var(rocs[[2]],method='delong')-2*pROC::cov(rocs[[1]],rocs[[2]],method='delong'))
  se<-sqrt(max(0,vv));stopifnot(is.finite(test$p.value),is.finite(se))
  td[i,`:=`(AUROC_P_DeLong_conditional=test$p.value,AUROC_DeLong_conditional_lower=d0-qnorm(.975)*se,AUROC_DeLong_conditional_upper=d0+qnorm(.975)*se)]
}
td[,AUROC_P_DeLong_conditional_Holm_all24:=p.adjust(AUROC_P_DeLong_conditional,'holm')]
td[,P_method:='full-refit approximate centered equal-tail bootstrap with +1 correction; supplementary AUROC DeLong conditions on frozen training fit']
stopifnot(all((td$AUROC_P_bootstrap_centered_2s<.05)==(td$AUROC_basic_lower>0|td$AUROC_basic_upper<0)),all((td$AUPRC_P_bootstrap_centered_2s<.05)==(td$AUPRC_basic_lower>0|td$AUPRC_basic_upper<0)))
fwrite(td,file.path(tdir,'model_differences.tsv'),sep='\t')
