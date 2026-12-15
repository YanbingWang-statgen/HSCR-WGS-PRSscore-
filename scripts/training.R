library(data.table)
setDTthreads(1)
spec <- fread('weights/S8_combined_weights.tsv')
reference <- fread('weights/Table1_training_results.tsv')
ph <- fread('replication/rep.pheno.txt')
cm <- fread('replication/comvar10snps.raw')
variants <- function(d) setdiff(names(d),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))
cols <- variants(cm)
src <- spec[match(sub('_.*','',cols),MarkerName)]
stopifnot(length(cols)==6,all(src$effect_allele==sub('.*_','',cols)))
gt <- as.matrix(cm[,..cols]); freq <- colSums(gt,na.rm=TRUE)/(2*nrow(gt))
for(j in seq_along(cols))gt[is.na(gt[,j]),j] <- freq[j]
z <- sweep(gt,2,2*freq,'-')
historical <- fread('../full.meta.10snps.txt')[match(src$MarkerName, MarkerName),Effect]
cm[, common:=drop(z %*% src$beta / 2)]
cm[, original:=drop(z %*% historical / 2)]
ph <- merge(ph, cm[,.(IID,common,original)],by='IID')
sets <- list(RET=c('GDNF','GFRA1','RET','NRTN'),EDNRB=c('EDN3','EDNRB'), TF=c('ZEB2','PHOX2B','SOX10'),NRG1=c('NRG1','NRG3','ERBB2','ERBB3','ERBB4'))
drop_nrg1 <- c('chr8_31497672_G_A_A','chr8_31497697_C_G_G','chr8_31497724_T_C_C','chr8_31497883_C_T_T','chr8_32453481_G_T_T')
rows <- lapply(names(sets),function(path){
  ref <- reference[pathway==path]; d<-copy(ph); nvar<-0L
  for(gene in sets[[path]]){
    raw<-fread(file.path(ref$source_version,paste0(gene,'.raw')));cc<-variants(raw)
    if(gene=='NRG1')cc<-setdiff(cc,drop_nrg1)
    a<-as.matrix(raw[,..cc]);stopifnot(all(a[!is.na(a)]%in%0:2));nvar<-nvar+ncol(a)
    v<-data.table(IID=raw$IID,dose=rowSums(a,na.rm=TRUE));setnames(v,'dose',gene);d<-merge(d,v,by='IID')
  }
  d[,burden:=rowSums(.SD),.SDcols=sets[[path]]]
  stopifnot(nrow(d)==438,sum(d$S)==150,nvar==ref$variant_columns,
     sum(d$S==1 & d$burden>0)==ref$case_carriers,sum(d$S==0 & d$burden>0)==ref$control_carriers,
     sum(d$burden[d$S==1])==ref$case_burden_sum,sum(d$burden[d$S==0])==ref$control_burden_sum)
  historical_fit<-glm(S~PC1+PC2+original+burden,d,family=binomial())
  stopifnot(abs(coef(historical_fit)['burden']-ref$beta)<1e-8)
  mod<-glm(S~PC1+PC2+common+burden,d,family=binomial())
  co<-coef(summary(mod))['burden',];ci<-suppressMessages(confint(mod,parm='burden'))
  # Detect separation using the same signed design matrix tested by the historical LP.
  name<-file.path(tempdir(),paste0(path,'.tsv'));fwrite(data.table(y=d$S,PC1=d$PC1,PC2=d$PC2,common=d$common,burden=d$burden),name,sep='\t')
  sep<-system2(Sys.getenv('SCIPY_PYTHON','python3'),c('scripts/separation.py',shQuote(name)),stdout=TRUE)
  stopifnot(length(sep)==1,sep %in% c('none','complete','quasi'),mod$converged)
  data.table(pathway=path,source_version=ref$source_version,variant_columns=nvar,case_n=150,case_carriers=ref$case_carriers,case_burden_sum=ref$case_burden_sum,control_n=288,control_carriers=ref$control_carriers,control_burden_sum=ref$control_burden_sum,historical_beta=ref$beta,beta=co[1],beta_lower=ci[1],beta_upper=ci[2],OR=exp(co[1]),OR_lower=exp(ci[1]),OR_upper=exp(ci[2]),p_wald=co[4],p_LRT=anova(update(mod,.~.-burden),mod,test='LRT')$'Pr(>Chi)'[2],SE=co[2],separation=sep)
})
res<-rbindlist(rows);res[,p_wald_bonferroni:=p.adjust(p_wald,'bonferroni')];res[,p_LRT_bonferroni:=p.adjust(p_LRT,'bonferroni')]
fwrite(res,'weights/Table1_training_results.tsv',sep='\t');print(res[,.(pathway,beta,OR,p_wald,separation)])
