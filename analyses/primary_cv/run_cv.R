source('scripts/scoring.R')
suppressPackageStartupMessages({library(data.table);library(pROC);library(PRROC)})
args<-commandArgs(trailingOnly=TRUE);B<-if(length(args))as.integer(args[1]) else 1000L;workers<-if(length(args)>1)as.integer(args[2]) else 4L
out<-'analyses/primary_cv';dir.create(out,showWarnings=FALSE);options(warn=1);setDTthreads(1);set.seed(20261108)
# No source() of legacy scripts: their output side effects and C-positive score are intentionally avoided.
ph<-fread('pheno1033_prs.saige.tca.ped');setorder(ph,Sample_ID);ar<-fread('all1033wgs.prs.csv');ar<-ar[match(ph$Sample_ID,Sample_ID)]
stopifnot(nrow(ph)==1033,!anyDuplicated(ph$Sample_ID),!anyNA(ar$Sample_ID),identical(as.character(ar$Sample_ID),as.character(ph$Sample_ID)),all(ar$SL==ph$SL),all(ar$Pheno==ph$Pheno),max(abs(ar$PC1-ph$PC1))<1e-10,max(abs(ar$PC2-ph$PC2))<1e-10)
y<-as.integer(ph$SL-1);strata<-ifelse(ph$Pheno=='0','Control',as.character(ph$Pheno));stopifnot(all(y==as.integer(strata!='Control')))
vc<-function(d)setdiff(names(d),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))
a<-fread('comvar.SLC.raw');b<-fread('common.var.new/4_96509169/rs6532569.raw');a<-merge(a[,c('IID',vc(a)),with=FALSE],b[,c('IID',vc(b)),with=FALSE],by='IID');a<-a[match(ph$Sample_ID,IID)];stopifnot(identical(as.character(a$IID),as.character(ph$Sample_ID)))
v<-vc(a);g<-as.matrix(a[,..v]);w<-fread('full.meta.11snps.txt');w<-w[match(sub('_.*','',v),MarkerName)];stopifnot(!anyNA(w$MarkerName),ncol(g)==11,all(toupper(w$Allele1)==sub('.*_','',v)),all(g[!is.na(g)]%in%0:2))
beta<-w$Effect;kk<-which(w$MarkerName=='4:96509169');stopifnot(length(kk)==1,beta[kk]==.2909,!anyNA(g[,kk]));beta[kk]<- -.2909; beta <- s8_beta(v)
weights<-trained_weights();cols<-c(RET='RET_prs.SLC',EDNRB='EDNRB_prs.SLC',TF='other_prs.SLC',NRG1='NRG1_prs.SLC');burden<-sapply(names(cols),function(path){s<-ar[[cols[path]]];z<-(s-min(s))*2/historical_scales[path];stopifnot(max(abs(z-round(z)))<1e-8);round(z)})
expected<-fread('analyses/discovery_summary/pathway_counts.tsv')
for(path in names(weights))for(gr in unique(strata)){
 r<-expected[pathway==path & group==gr];ii<-strata==gr;stopifnot(nrow(r)==1,sum(ii)==r$n,sum(burden[ii,path]>0)==r$carriers,sum(burden[ii,path])==r$burden_sum)
}
# Check no repeated counted allele columns across genes/pathways for the pooled comparator.
manifest<-unique(fread('analyses/discovery_summary/deliverables/Discovery_variant_counts.tsv')[,.(pathway,gene,variant)])
stopifnot(!anyDuplicated(manifest$variant))
pooling<-rowSums(burden);N<-length(y);rep_n<-10L;K<-5L;folds<-matrix(NA_integer_,N,rep_n)
for(rr in seq_len(rep_n))for(gr in unique(strata)){ii<-which(strata==gr);folds[ii,rr]<-sample(rep(seq_len(K),length.out=length(ii)))}
modelnames<-c('common','pooled','pathways');popnames<-c('all_global','Long_global','Long_dedicated');long<-strata!='Short'
# Training-only common imputation/centering; preserve legacy p imputation rule.
make_features<-function(train,freq){
 wf<-freq[train];den<-sum(wf);pg<-colSums(g[train,,drop=FALSE]*wf,na.rm=TRUE)/(2*den);gg<-g
 for(j in seq_len(ncol(gg)))gg[is.na(gg[,j]),j]<-pg[j]
 common<-drop(sweep(gg,2,2*pg,'-')%*%beta/2)
 means<-colSums(burden[train,,drop=FALSE]*wf)/den;sc<-sweep(sweep(burden,2,means,'-'),2,weights/2,'*')
 base<-cbind('(Intercept)'=1,PC1=ph$PC1,PC2=ph$PC2,common=common)
 list(common=base,pooled=cbind(base,pooled_burden=pooling),pathways=cbind(base,sc))
}
# Firth penalized likelihood fallback is used consistently for all comparators in a training fold if any ML fit is unstable.
# Its intercept is subsequently recalibrated against training outcomes only (FLIC).
fit_one<-function(X,train,freq,firth=FALSE){
 tr<-train[freq[train]>0];ww<-freq[tr];xx<-X[tr,,drop=FALSE];means<-colSums(xx*ww)/sum(ww);means[1]<-0;sd<-sqrt(colSums(sweep(xx,2,means,'-')^2*ww)/sum(ww));sd[1]<-1
 keep<-which(sd>1e-12);xs<-sweep(sweep(xx[,keep,drop=FALSE],2,means[keep],'-'),2,sd[keep],'/');qt<-qr(xs*sqrt(ww),tol=1e-9);active<-sort(qt$pivot[seq_len(qt$rank)]);keep<-keep[active];xs<-xs[,active,drop=FALSE];xt<-sweep(sweep(X[,keep,drop=FALSE],2,means[keep],'-'),2,sd[keep],'/');warnings<-character()
 fit<-withCallingHandlers(glm.fit(xs,y[tr],weights=ww,family=binomial(),control=glm.control(maxit=100,epsilon=1e-9)),warning=function(e){warnings<<-c(warnings,conditionMessage(e));invokeRestart('muffleWarning')})
 cs<-fit$coefficients;se<-tryCatch(sqrt(diag(chol2inv(qr.R(fit$qr)))),error=function(e)rep(Inf,length(cs)))
 unstable<-!isTRUE(fit$converged)||any(!is.finite(cs))||max(abs(cs))>20||any(!is.finite(se))||max(se)>10||any(grepl('did not converge|numerically 0 or 1',warnings))
 if(firth){
  softplus<-function(x)pmax(x,0)+log1p(exp(-abs(x)))
  obj<-function(bb,grad=FALSE){eta<-drop(xs%*%bb);pp<-plogis(eta);vw<-pmax(pp*(1-pp),1e-14)*ww;I<-crossprod(xs,xs*vw);ch<-tryCatch(chol(I),error=function(e)NULL)
   if(is.null(ch))return(if(grad)rep(1e8,length(bb)) else 1e20)
   if(!grad)return(-sum(ww*(y[tr]*eta-softplus(eta)))-sum(log(diag(ch))))
   inv<-chol2inv(ch);h<-rowSums((xs%*%inv)*xs)*vw; -drop(crossprod(xs,ww*(y[tr]-pp)+h*(.5-pp)))
  }
  start<-if(all(is.finite(cs)))pmax(pmin(cs,5),-5) else rep(0,ncol(xs));opt<-optim(start,obj,function(bb)obj(bb,TRUE),method='BFGS',control=list(maxit=400,reltol=1e-10));if(opt$convergence!=0)stop('Firth optimization failed')
  cs<-opt$par;eta_tr<-drop(xs%*%cs);delta<-uniroot(function(z)sum(ww*(plogis(eta_tr+z)-y[tr])),c(-50,50),tol=1e-10)$root;cs[1]<-cs[1]+delta
 }
 pred<-plogis(drop(xt%*%cs));if(any(!is.finite(pred)))stop('Nonfinite probabilities')
 rawcoef<-setNames(rep(0,ncol(X)),colnames(X));rawcoef[keep]<-cs/sd[keep];rawcoef[1]<-rawcoef[1]-sum(means[keep[-1]]*rawcoef[keep[-1]])
 list(pred=pred,coef=rawcoef,unstable=unstable,warnings=length(warnings),removed=ncol(X)-length(keep),firth=firth)
}
fit_group<-function(features,train,freq){
 fits<-lapply(features,fit_one,train=train,freq=freq)
 if(any(vapply(fits,`[[`,logical(1),'unstable')))fits<-lapply(features,fit_one,train=train,freq=freq,firth=TRUE)
 fits
}
metrics<-function(pred,idx,freq){
 iii<-rep(idx,times=freq[idx]);yy<-y[iii];scores<-pred[iii];stopifnot(any(yy==0),any(yy==1))
 c(AUROC=as.numeric(pROC::auc(pROC::roc(yy,scores,levels=c(0,1),direction='<',quiet=TRUE))),AUPRC=PRROC::pr.curve(scores.class0=scores[yy==1],scores.class1=scores[yy==0])$auc.integral)
}
run_cv<-function(freq=rep(1L,N),save_predictions=FALSE){
 pred<-array(NA_real_,c(N,rep_n,length(modelnames),2),dimnames=list(NULL,NULL,modelnames,c('global','dedicated')));fits_firth<-0L;removed<-0L;warning_n<-0L
 for(rr in seq_len(rep_n))for(ff in seq_len(K))for(regime in c('global','dedicated')){
  eligible<-if(regime=='global')rep(TRUE,N) else long;tr<-which(folds[,rr]!=ff & eligible & freq>0);te<-which(folds[,rr]==ff & eligible)
  fe<-make_features(tr,freq);fg<-fit_group(fe,tr,freq)
  for(mod in modelnames){ft<-fg[[mod]];pred[te,rr,mod,regime]<-ft$pred[te];fits_firth<-fits_firth+as.integer(ft$firth);removed<-removed+ft$removed;warning_n<-warning_n+ft$warnings}
 }
 stopifnot(!anyNA(pred[,,,1]),!anyNA(pred[long,,,2]))
 ms<-list()
 for(rr in seq_len(rep_n))for(pop in popnames)for(mod in modelnames){
  eligible<-if(pop=='all_global')seq_len(N) else which(long);regime<-if(pop=='Long_dedicated')'dedicated' else 'global';mt<-metrics(pred[,rr,mod,regime],eligible,freq)
  ms[[length(ms)+1]]<-data.table(repetition=rr,population=pop,model=mod,AUROC=mt[1],AUPRC=mt[2])
 }
 list(metrics=rbindlist(ms),diagnostics=c(firth_fits=fits_firth,rank_removed_terms=removed,warnings=warning_n),predictions=if(save_predictions)pred else NULL)
}
stopifnot(identical(folds,readRDS('analyses/primary_cv/analysis_state.rds')$folds))
cat('INPUT VERIFIED: N=',N,'cases=',sum(y),'Long=',sum(strata=='Long'),'seed=20261108\n');flush.console()
point<-run_cv(save_predictions=TRUE);fwrite(point$metrics,file.path(out,'cv_repeat_metrics.tsv'),sep='\t');cat('POINT DIAGNOSTICS\n');print(point$diagnostics);print(point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)]);flush.console()
# Apparent metrics are calculated for comparison, not called validation.
app<-list();coefs<-list();freq1<-rep(1L,N)
for(pop in c('all_global','Long_dedicated')){
 ii<-if(pop=='all_global')seq_len(N) else which(long);fe<-make_features(ii,freq1);fits<-fit_group(fe,ii,freq1)
 for(mod in modelnames){
  mt<-metrics(fits[[mod]]$pred,ii,freq1);app[[length(app)+1]]<-data.table(population=pop,model=mod,AUROC=mt[1],AUPRC=mt[2]);coefs[[length(coefs)+1]]<-data.table(population=pop,model=mod,term=names(fits[[mod]]$coef),coefficient=unname(fits[[mod]]$coef))
 }
 if(pop=='all_global')for(mod in modelnames){mt<-metrics(fits[[mod]]$pred,which(long),freq1);app[[length(app)+1]]<-data.table(population='Long_global',model=mod,AUROC=mt[1],AUPRC=mt[2])}
}
apparent<-rbindlist(app);fwrite(rbindlist(coefs),file.path(out,'locked_model_coefficients.tsv'),sep='\t')
# Shared, stratified participant bootstrap; duplicates retain their original fold in every repetition.
boot_one<-function(bb){set.seed(20261108+bb*101);ids<-unlist(lapply(unique(strata),function(gr){ii<-which(strata==gr);sample(ii,length(ii),replace=TRUE)}));freq<-tabulate(ids,nbins=N)
 tryCatch({z<-run_cv(freq);list(id=bb,summary=z$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)],diagnostics=z$diagnostics)},error=function(e)list(id=bb,error=conditionMessage(e)))
}
statefile<-file.path(out,'analysis_state.rds');boots<-list()
if(file.exists(statefile)){prev<-readRDS(statefile);if(identical(prev$folds,folds)&&identical(prev$weights,weights)&&identical(prev$beta,beta))boots<-prev$bootstrap}

remaining<-setdiff(seq_len(B),vapply(boots,function(x)x$id,integer(1)));started<-proc.time()[3]
for(start in seq(1,max(1,length(remaining)),by=20)){
 if(!length(remaining))break
 ids<-remaining[start:min(start+19,length(remaining))];batch<-if(workers>1)parallel::mclapply(ids,boot_one,mc.cores=workers,mc.set.seed=FALSE) else lapply(ids,boot_one);boots<-c(boots,batch)
 saveRDS(list(folds=folds,weights=weights,beta=beta,point=point,apparent=apparent,bootstrap=boots,seed=20261108,session=sessionInfo(),input_hashes=tools::md5sum(c('weights/S8_combined_weights.tsv','weights/Table1_training_results.tsv','scripts/scoring.R','comvar.SLC.raw','common.var.new/4_96509169/rs6532569.raw','pheno1033_prs.saige.tca.ped','all1033wgs.prs.csv'))),statefile,compress=FALSE)
 cat('BOOTSTRAP',length(boots),'of',B,'elapsed',round(proc.time()[3]-started,1),'seconds; failures',sum(vapply(boots,function(z)!is.null(z$error),logical(1))),'\n');flush.console()
}

valid<-Filter(function(x)is.null(x$error)&&x$id<=B,boots);bad<-Filter(function(x)!is.null(x$error)&&x$id<=B,boots);stopifnot(length(valid)>0)
bootlong<-rbindlist(lapply(valid,function(x)copy(x$summary)[,bootstrap:=x$id]));pt<-point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC),AUROC_split_min=min(AUROC),AUROC_split_max=max(AUROC),AUPRC_split_min=min(AUPRC),AUPRC_split_max=max(AUPRC)),by=.(population,model)];res<-list()
for(i in seq_len(nrow(pt)))for(met in c('AUROC','AUPRC')){
 row<-pt[i];vals<-bootlong[population==row$population & model==row$model][[met]];z<-row[[met]];qs<-quantile(vals,c(.025,.975));av<-apparent[population==row$population & model==row$model][[met]]
 res[[length(res)+1]]<-data.table(population=row$population,model=row$model,metric=met,apparent=av,CV=z,split_min=row[[paste0(met,'_split_min')]],split_max=row[[paste0(met,'_split_max')]],CI_basic_lower=max(0,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,bootstrap_success=length(vals),bootstrap_requested=B)
}
result<-rbindlist(res);fwrite(result,file.path(out,'performance_summary.tsv'),sep='\t')
comparisons<-list(c('pathways','common'),c('pooled','common'),c('pathways','pooled'));dr<-list()
for(pop in popnames)for(cp in comparisons)for(met in c('AUROC','AUPRC')){
 z<-pt[population==pop & model==cp[1]][[met]]-pt[population==pop & model==cp[2]][[met]];a<-bootlong[population==pop & model==cp[1]];b<-bootlong[population==pop & model==cp[2]];b<-b[match(a$bootstrap,bootstrap)];vals<-a[[met]]-b[[met]];qs<-quantile(vals,c(.025,.975))
 dr[[length(dr)+1]]<-data.table(population=pop,comparison=paste(cp,collapse=' minus '),metric=met,delta=z,CI_basic_lower=max(-1,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,bootstrap_success=length(vals),bootstrap_requested=B)
}
delta<-rbindlist(dr);fwrite(delta,file.path(out,'paired_model_differences.tsv'),sep='\t')
cat('FINAL PERFORMANCE\n');print(result);cat('FINAL DIFFERENCES\n');print(delta);cat('POINT_FIRTH_FITS',point$diagnostics['firth_fits'],'BOOTSTRAP_FIRTH_FITS',sum(vapply(valid,function(x)x$diagnostics['firth_fits'],numeric(1))),'BOOTSTRAP_FAILURES',length(bad),'\n')
