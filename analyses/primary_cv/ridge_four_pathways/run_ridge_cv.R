source('scripts/scoring.R')
.libPaths(c('/tmp/hscr_r_lib',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(pROC);library(PRROC);library(glmnet)})
args<-commandArgs(trailingOnly=TRUE);B<-if(length(args))as.integer(args[1]) else 1000L;workers<-if(length(args)>1)as.integer(args[2]) else 4L
out<-'analyses/primary_cv/ridge_four_pathways';dir.create(out,showWarnings=FALSE);setDTthreads(1);set.seed(20261108);options(warn=1)
glmnet.control(fdev=0,devmax=1)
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
baseline<-readRDS('analyses/primary_cv/analysis_state.rds')
stopifnot(identical(folds,baseline$folds),identical(beta,baseline$beta),identical(weights,baseline$weights),length(baseline$bootstrap)==1000,
          all(tools::md5sum(names(baseline$input_hashes))==baseline$input_hashes))
modelnames<-c('common','pathways');popnames<-c('all_global','Long_global','Long_dedicated');long<-strata!='Short'
lambda_grid<-10^seq(2,-6,length.out=41);innerK<-5L
inputfiles<-c(names(baseline$input_hashes),'analyses/primary_cv/analysis_state.rds',file.path(out,'run_ridge_cv.R'))
input_hashes<-tools::md5sum(unique(inputfiles))
# All imputation, score centering and scaling are learned from this exact training set.
# Historical p (rather than 2p) replacement is preserved for controlled comparison.
make_features<-function(train,freq){
 wf<-freq[train];den<-sum(wf);pg<-colSums(g[train,,drop=FALSE]*wf,na.rm=TRUE)/(2*den);gg<-g
 for(j in seq_len(ncol(gg)))gg[is.na(gg[,j]),j]<-pg[j]
 common<-drop(sweep(gg,2,2*pg,'-')%*%beta/2)
 means<-colSums(burden[train,,drop=FALSE]*wf)/den;sc<-sweep(sweep(burden,2,means,'-'),2,weights/2,'*')
 base<-cbind(PC1=ph$PC1,PC2=ph$PC2,common=common)
 list(common=base,pathways=cbind(base,sc))
}
standardize_training<-function(X,tr,freq){
 ww<-freq[tr];mu<-colSums(X[tr,,drop=FALSE]*ww)/sum(ww)
 ss<-sqrt(colSums(sweep(X[tr,,drop=FALSE],2,mu,'-')^2*ww)/sum(ww));keep<-which(ss>1e-12)
 stopifnot(length(keep)>=2)
 list(x=sweep(sweep(X[,keep,drop=FALSE],2,mu[keep],'-'),2,ss[keep],'/'),mu=mu,sd=ss,keep=keep)
}
ridge_path<-function(X,tr,freq){
 st<-standardize_training(X,tr,freq)
 fit<-glmnet(st$x[tr,,drop=FALSE],y[tr],weights=freq[tr],family='binomial',alpha=0,
             lambda=lambda_grid,intercept=TRUE,standardize=FALSE,control=list(thresh=1e-10,maxit=100000))
 stopifnot(fit$jerr==0,length(fit$lambda)==length(lambda_grid),max(abs(fit$lambda-lambda_grid))<1e-10,all(is.finite(fit$beta)),all(is.finite(fit$a0)))
 list(fit=fit,st=st)
}
linear_path<-function(z,idx){sweep(z$st$x[idx,,drop=FALSE]%*%as.matrix(z$fit$beta),2,z$fit$a0,'+')}
softplus<-function(x)pmax(x,0)+log1p(exp(-abs(x)))
inner_folds<-function(tr,rr,ff,regime){
 set.seed(20261108+rr*1000L+ff*10L+as.integer(regime=='dedicated'))
 fi<-rep(NA_integer_,N)
 for(gr in unique(strata[tr])){ii<-tr[strata[tr]==gr];stopifnot(length(ii)>=innerK);fi[ii]<-sample(rep(seq_len(innerK),length.out=length(ii)))}
 stopifnot(!anyNA(fi[tr]));fi
}
tune_and_fit<-function(tr,te,freq,rr,ff,regime,save_coef=FALSE){
 fi<-inner_folds(tr,rr,ff,regime);loss<-matrix(0,2,length(lambda_grid),dimnames=list(modelnames,NULL))
 for(jj in seq_len(innerK)){
  it<-tr[fi[tr]!=jj];iv<-tr[fi[tr]==jj];stopifnot(!length(intersect(it,iv)),length(unique(y[it]))==2,length(unique(y[iv]))==2)
  fe<-make_features(it,freq)
  for(mod in modelnames){
   z<-ridge_path(fe[[mod]],it,freq);eta<-linear_path(z,iv)
   loss[mod,]<-loss[mod,]+colSums((softplus(eta)-eta*y[iv])*freq[iv])
  }
 }
 loss<-loss/sum(freq[tr]);chosen<-apply(loss,1,which.min) # descending lambda gives stronger penalty for exact ties
 fe<-make_features(tr,freq);pred<-matrix(NA_real_,length(te),2,dimnames=list(NULL,modelnames));dg<-list();co<-list()
 for(mod in modelnames){
  z<-ridge_path(fe[[mod]],tr,freq);jj<-chosen[mod];eta<-linear_path(z,te)[,jj];pred[,mod]<-plogis(eta)
  cs<-as.numeric(z$fit$beta[,jj]);aa<-z$fit$a0[jj];st<-z$st
  eta_tr<-drop(st$x[tr,,drop=FALSE]%*%cs)+aa;pp<-plogis(eta_tr)
  grad<-drop(crossprod(st$x[tr,,drop=FALSE],freq[tr]*(pp-y[tr])))/sum(freq[tr])+lambda_grid[jj]*cs
  ierr<-abs(sum(freq[tr]*(pp-y[tr]))/sum(freq[tr]));kkt<-max(abs(grad),ierr)
  stopifnot(all(is.finite(pred[,mod])),all(is.finite(cs)),is.finite(kkt),kkt<1e-3)
  dg[[mod]]<-data.table(repetition=rr,fold=ff,regime=regime,model=mod,lambda_index=jj,lambda=lambda_grid[jj],inner_logloss=loss[mod,jj],grid_edge=jj%in%c(1,length(lambda_grid)),removed=ncol(fe[[mod]])-length(st$keep),max_abs_standardized_slope=max(abs(cs)),KKT_max=kkt)
  if(save_coef){
   raw<-setNames(rep(0,ncol(fe[[mod]])),colnames(fe[[mod]]));raw[st$keep]<-cs/st$sd[st$keep]
   co[[mod]]<-data.table(repetition=rr,fold=ff,regime=regime,model=mod,term=c('(Intercept)',names(raw)),coefficient=c(aa-sum(st$mu*raw),raw))
  }
 }
 list(pred=pred,diagnostics=rbindlist(dg),coefficients=if(save_coef)rbindlist(co)else NULL)
}
metrics<-function(pred,idx,freq){
 iii<-rep(idx,times=freq[idx]);yy<-y[iii];scores<-pred[iii];stopifnot(any(yy==0),any(yy==1))
 c(AUROC=as.numeric(pROC::auc(pROC::roc(yy,scores,levels=c(0,1),direction='<',quiet=TRUE))),AUPRC=PRROC::pr.curve(scores.class0=scores[yy==1],scores.class1=scores[yy==0])$auc.integral)
}
run_ridge_cv<-function(freq=rep(1L,N),save_details=FALSE){
 pred<-array(NA_real_,c(N,rep_n,2,2),dimnames=list(NULL,NULL,modelnames,c('global','dedicated')));dg<-list();co<-list()
 for(rr in seq_len(rep_n))for(ff in seq_len(K))for(regime in c('global','dedicated')){
  eligible<-if(regime=='global')rep(TRUE,N)else long;tr<-which(folds[,rr]!=ff & eligible & freq>0);te<-which(folds[,rr]==ff & eligible)
  z<-tune_and_fit(tr,te,freq,rr,ff,regime,save_details);pred[te,rr,,regime]<-z$pred;dg[[length(dg)+1]]<-z$diagnostics
  if(save_details)co[[length(co)+1]]<-z$coefficients
 }
 stopifnot(!anyNA(pred[,,,1]),!anyNA(pred[long,,,2]));ms<-list()
 for(rr in seq_len(rep_n))for(pop in popnames)for(mod in modelnames){
  ii<-if(pop=='all_global')seq_len(N)else which(long);regime<-if(pop=='Long_dedicated')'dedicated'else'global';mt<-metrics(pred[,rr,mod,regime],ii,freq)
  ms[[length(ms)+1]]<-data.table(repetition=rr,population=pop,model=mod,AUROC=mt[1],AUPRC=mt[2])
 }
 dd<-rbindlist(dg);ds<-dd[,.(fits=.N,edge_low=sum(lambda_index==length(lambda_grid)),edge_high=sum(lambda_index==1),removed=sum(removed),max_abs_standardized_slope=max(max_abs_standardized_slope),KKT_max=max(KKT_max),mean_log10_lambda=mean(log10(lambda))),by=.(regime,model)]
 list(metrics=rbindlist(ms),diagnostics=ds,predictions=if(save_details)pred else NULL,tuning=if(save_details)dd else NULL,coefficients=if(save_details)rbindlist(co)else NULL)
}
boot_one<-function(bb){
 set.seed(20261108+bb*101);ids<-unlist(lapply(unique(strata),function(gr){ii<-which(strata==gr);sample(ii,length(ii),replace=TRUE)}));freq<-tabulate(ids,nbins=N)
 tryCatch({z<-run_ridge_cv(freq);list(id=bb,summary=z$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)],diagnostics=z$diagnostics)},error=function(e)list(id=bb,error=conditionMessage(e)))
}
statefile<-file.path(out,'analysis_state.rds');boots<-list();point<-NULL
if(file.exists(statefile)){
 prev<-readRDS(statefile);stopifnot(identical(prev$input_hashes,input_hashes),identical(prev$lambda_grid,lambda_grid),identical(prev$folds,folds));boots<-prev$bootstrap;point<-prev$point
}
if(is.null(point)){
 t0<-proc.time()[3];point<-run_ridge_cv(save_details=TRUE)
 cat('POINT elapsed',round(proc.time()[3]-t0,1),'s\n');print(point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)]);print(point$diagnostics);flush.console()
}
save_state<-function(){saveRDS(list(folds=folds,weights=weights,beta=beta,lambda_grid=lambda_grid,innerK=innerK,point=point,bootstrap=boots,seed=20261108,input_hashes=input_hashes,session=sessionInfo()),statefile)}
save_state()

remaining<-setdiff(seq_len(B),vapply(boots,function(x)x$id,integer(1)));started<-proc.time()[3]
for(start in seq(1,max(1,length(remaining)),by=20)){
 if(!length(remaining))break
 ids<-remaining[start:min(start+19,length(remaining))];batch<-if(workers>1)parallel::mclapply(ids,boot_one,mc.cores=workers,mc.set.seed=FALSE)else lapply(ids,boot_one);boots<-c(boots,batch);save_state()
 cat('BOOTSTRAP',length(boots),'of',B,'elapsed',round(proc.time()[3]-started,1),'seconds; failures',sum(vapply(boots,function(z)!is.null(z$error),logical(1))),'\n');flush.console()
}

valid<-Filter(function(x)is.null(x$error)&&x$id<=B,boots);bad<-Filter(function(x)!is.null(x$error)&&x$id<=B,boots)
if(length(bad)){print(bad);stop('Bootstrap failures must be resolved; no failed resamples silently discarded')}
stopifnot(length(valid)==B)
bootlong<-rbindlist(lapply(valid,function(x)copy(x$summary)[,bootstrap:=x$id]))
pt<-point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC),AUROC_split_min=min(AUROC),AUROC_split_max=max(AUROC),AUPRC_split_min=min(AUPRC),AUPRC_split_max=max(AUPRC)),by=.(population,model)]
res<-list()
for(i in seq_len(nrow(pt)))for(met in c('AUROC','AUPRC')){
 row<-pt[i];vals<-bootlong[population==row$population & model==row$model][[met]];z<-row[[met]];qs<-quantile(vals,c(.025,.975))
 res[[length(res)+1]]<-data.table(population=row$population,model=row$model,metric=met,CV=z,split_min=row[[paste0(met,'_split_min')]],split_max=row[[paste0(met,'_split_max')]],CI_basic_lower=max(0,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,bootstrap_success=B)
}
fwrite(rbindlist(res),file.path(out,'performance_summary.tsv'),sep='\t')
# Explicit ID pairing with previously saved ML/Firth predictions from identical outer folds/resamples.
oldpt<-baseline$point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)]
oldboot<-rbindlist(lapply(baseline$bootstrap,function(x)copy(x$summary)[,bootstrap:=x$id]))
dr<-list()
for(pop in popnames)for(cp in c('ridge_pathways minus ridge_common','ridge_pathways minus previous_pathways'))for(met in c('AUROC','AUPRC')){
 a<-bootlong[population==pop & model=='pathways'];z1<-pt[population==pop & model=='pathways'][[met]]
 if(cp=='ridge_pathways minus ridge_common'){b<-bootlong[population==pop & model=='common'];z2<-pt[population==pop & model=='common'][[met]]}else{b<-oldboot[population==pop & model=='pathways'];z2<-oldpt[population==pop & model=='pathways'][[met]]}
 b<-b[match(a$bootstrap,bootstrap)];stopifnot(identical(a$bootstrap,b$bootstrap),!anyNA(b[[met]]));vals<-a[[met]]-b[[met]];z<-z1-z2;qs<-quantile(vals,c(.025,.975));ee<-vals-z;nn<-min(sum(ee<=z),sum(ee>=z))
 dr[[length(dr)+1]]<-data.table(population=pop,comparison=cp,metric=met,delta=z,CI_basic_lower=max(-1,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,P_bootstrap_centered_2s=min(1,2*(nn+1)/(B+1)),P_MCSE_approx=2*sqrt((nn/B)*(1-nn/B)/B),bootstrap_success=B)
}
delta<-rbindlist(dr);delta[,P_Holm_all12:=p.adjust(P_bootstrap_centered_2s,'holm')];fwrite(delta,file.path(out,'paired_model_differences.tsv'),sep='\t')
fwrite(point$tuning,file.path(out,'fold_tuning.tsv'),sep='\t')
cat('FINAL DIFFERENCES\n');print(delta);cat('BOOTSTRAP DIAGNOSTICS\n');print(rbindlist(lapply(valid,function(z)z$diagnostics))[,.(fits=sum(fits),edge_low=sum(edge_low),edge_high=sum(edge_high),removed=sum(removed),max_abs_standardized_slope=max(max_abs_standardized_slope),KKT_max=max(KKT_max)),by=.(regime,model)])
