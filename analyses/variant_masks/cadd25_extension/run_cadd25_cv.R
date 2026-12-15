source('scripts/scoring.R')
# User-requested exploratory CADD>=25 extension after CADD>=20 results were available.
# Preserve original Item6 inputs and fits; verify deterministic reuse of its matched Firth anchors.
suppressPackageStartupMessages({library(data.table);library(pROC);library(PRROC)})
args<-commandArgs(trailingOnly=TRUE);B<-if(length(args))as.integer(args[1])else 1000L
workers<-if(length(args)>1)as.integer(args[2])else 4L
stopifnot(B==1000L,workers>=1L);setDTthreads(1);options(warn=1)
out<-'analyses/variant_masks/cadd25_extension';oldpath<-'analyses/variant_masks/analysis_state.rds'
old<-readRDS(oldpath);seed<-old$config$seed;K<-old$config$K;rep_n<-old$config$rep_n
stopifnot(seed==20261108L,K==5L,rep_n==10L,length(old$bootstrap)==B,
 all(old$point$joint_fallback_mask),all(vapply(old$bootstrap,function(z)is.null(z$error)&&all(z$joint_fallback_mask),logical(1))),
 setequal(vapply(old$bootstrap,function(z)z$id,integer(1)),seq_len(B)),
 all(tools::md5sum(names(old$input_hashes))==old$input_hashes))
source_file<-'analyses/primary_cv/run_cv.R';exprs<-as.list(parse(file=source_file))
fexp<-Filter(function(e)is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('fit_one')),exprs)
stopifnot(length(fexp)==1L);eval(fexp[[1]],envir=.GlobalEnv)
ph<-fread('pheno1033_prs.saige.tca.ped');setorder(ph,Sample_ID);N<-nrow(ph);y<-as.integer(ph$SL-1L)
strata<-ifelse(ph$Pheno=='0','Control',as.character(ph$Pheno));long<-strata!='Short'
gb<-fread(file.path(out,'cadd25_burdens.tsv'));gb<-gb[match(ph$Sample_ID,Sample_ID)]
prior<-fread('analyses/variant_masks/mask_burdens.tsv');prior<-prior[match(ph$Sample_ID,Sample_ID)]
stopifnot(N==1033L,identical(as.character(ph$Sample_ID),as.character(old$participant_ids)),
 identical(as.character(gb$Sample_ID),as.character(ph$Sample_ID)),identical(as.character(prior$Sample_ID),as.character(ph$Sample_ID)),
 all(gb$group==strata),all(gb$y==y),all(y==as.integer(strata!='Control')),
 max(abs(gb$PC1-ph$PC1))<1e-10,max(abs(gb$PC2-ph$PC2))<1e-10,sum(gb$EDNRB_deletion)==3L,
 all(gb$EDNRB_deletion==prior$EDNRB_deletion))
weights<-old$weights;paths<-names(weights)
burden<-as.matrix(gb[,paste0('cadd25_',paths),with=FALSE]);colnames(burden)<-paths
orig<-as.matrix(prior[,paste0('original_',paths),with=FALSE]);colnames(orig)<-paths
stopifnot(all(burden>=as.matrix(prior[,paste0('plof_only_',paths),with=FALSE])),
 all(burden<=as.matrix(prior[,paste0('cadd20_',paths),with=FALSE])),all(burden>=0),all(burden==round(burden)))
vc<-function(d)setdiff(names(d),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))
a<-fread('comvar.SLC.raw');b<-fread('common.var.new/4_96509169/rs6532569.raw')
a<-merge(a[,c('IID',vc(a)),with=FALSE],b[,c('IID',vc(b)),with=FALSE],by='IID');a<-a[match(ph$Sample_ID,IID)]
v<-vc(a);g<-as.matrix(a[,..v]);w<-fread('full.meta.11snps.txt');w<-w[match(sub('_.*','',v),MarkerName)]
stopifnot(identical(as.character(a$IID),as.character(ph$Sample_ID)),ncol(g)==11L,!anyNA(w$MarkerName),
 all(toupper(w$Allele1)==sub('.*_','',v)),all(g[!is.na(g)]%in%0:2))
beta<-w$Effect;j<-which(w$MarkerName=='4:96509169');stopifnot(length(j)==1,beta[j]==.2909,!anyNA(g[,j]));beta[j]<- -.2909; beta <- s8_beta(v)
stopifnot(identical(beta,old$beta));folds<-old$folds
set.seed(seed);checkfold<-matrix(NA_integer_,N,rep_n)
for(rr in seq_len(rep_n))for(gr in unique(strata)){ii<-which(strata==gr);checkfold[ii,rr]<-sample(rep(seq_len(K),length.out=length(ii)))}
stopifnot(identical(checkfold,folds))
popnames<-c('all_global','Long_global')
inputs<-unique(c(oldpath,names(old$input_hashes),'analyses/variant_masks/performance_summary.tsv','analyses/variant_masks/paired_model_differences.tsv',file.path(out,c('cadd25_burdens.tsv','cadd25_metadata.json','cadd25_variant_manifest.tsv','run_cadd25_cv.R'))))
input_hashes<-tools::md5sum(inputs);stopifnot(!anyNA(input_hashes))
config<-list(B=B,seed=seed,K=K,rep_n=rep_n,mask='same predicted LoF/splice plus original missense CADD>=25; same separate3EDNRBdeletions',
 status='User requested after CADD20 results; exploratory extension',reuse='Original5-model joint fallback TRUE for all point/1000bootstrap folds, guaranteeing same six-model Firth policy',
 formal_family=24L,previous_Holm16='Retained as initial-analysis history; expanded Holm24 used for extended-family inference')
make_features<-function(train,freq){
 wf<-freq[train];den<-sum(wf);pg<-colSums(g[train,,drop=FALSE]*wf,na.rm=TRUE)/(2*den);gg<-g
 for(k in seq_len(ncol(gg)))gg[is.na(gg[,k]),k]<-pg[k]
 common<-drop(sweep(gg,2,2*pg,'-')%*%beta/2)
 base<-cbind('(Intercept)'=1,PC1=ph$PC1,PC2=ph$PC2,common=common)
 score<-function(bb){mu<-colSums(bb[train,,drop=FALSE]*wf)/den;sweep(sweep(bb,2,mu,'-'),2,weights/2,'*')}
 list(cadd25=cbind(base,score(burden)),common=base,pathways=cbind(base,score(orig)))
}
metrics<-function(pred,idx,freq){
 ids<-rep(idx,times=freq[idx]);yy<-y[ids];scores<-pred[ids]
 stopifnot(any(yy==0),any(yy==1),all(is.finite(scores)))
 c(AUROC=as.numeric(pROC::auc(pROC::roc(yy,scores,levels=c(0,1),direction='<',quiet=TRUE))),
 AUPRC=PRROC::pr.curve(scores.class0=scores[yy==1],scores.class1=scores[yy==0])$auc.integral)
}
summarize<-function(pred,freq){
 r<-list();for(rr in seq_len(rep_n))for(pop in popnames){idx<-if(pop=='all_global')seq_len(N)else which(long);mt<-metrics(pred[,rr],idx,freq)
 r[[length(r)+1L]]<-data.table(repetition=rr,population=pop,model='cadd25',AUROC=mt[1],AUPRC=mt[2])};rbindlist(r)
}
run_new<-function(freq=rep(1L,N),save=FALSE,verify_old=FALSE,old_id=NULL){
 pred<-matrix(NA_real_,N,rep_n);oldpred<-if(verify_old)array(NA_real_,c(N,rep_n,2),dimnames=list(NULL,NULL,c('common','pathways')))else NULL
 diag<-c(firth_fits=0L,rank_removed_terms=0L,initial_ML_warnings=0L);coefs<-list()
 for(rr in seq_len(rep_n))for(ff in seq_len(K)){
 tr<-which(folds[,rr]!=ff & freq>0);te<-which(folds[,rr]==ff);fe<-make_features(tr,freq)
 # All old5 fallback flags are TRUE, so the six-model shared policy necessarily uses Firth here.
 ft<-fit_one(fe$cadd25,tr,freq,firth=TRUE);pred[te,rr]<-ft$pred[te]
 diag<-diag+c(firth_fits=1L,rank_removed_terms=ft$removed,initial_ML_warnings=ft$warnings)
 if(save)coefs[[length(coefs)+1L]]<-data.table(repetition=rr,fold=ff,term=names(ft$coef),coefficient=unname(ft$coef))
 if(verify_old)for(mod in c('common','pathways')){z<-fit_one(fe[[mod]],tr,freq,firth=TRUE);oldpred[te,rr,mod]<-z$pred[te]}
 }
 stopifnot(!anyNA(pred));ms<-summarize(pred,freq);maxdiff<-NA_real_
 if(verify_old){
 if(is.null(old_id)){
 expected<-old$point$predictions[,,c('common','pathways'),drop=FALSE];maxdiff<-max(abs(oldpred-expected))
 }else{
 expected<-old$bootstrap[[match(old_id,vapply(old$bootstrap,function(z)z$id,integer(1)))]]$summary
 dd<-list();for(mod in c('common','pathways')){z<-summarize(oldpred[,,mod],freq);z[,model:=mod];dd[[mod]]<-z}
 obs<-rbindlist(dd)[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)]
 ex<-expected[model%in%c('common','pathways')];setorderv(obs,c('population','model'));setorderv(ex,c('population','model'))
 stopifnot(identical(obs[,.(population,model)],ex[,.(population,model)]));maxdiff<-max(abs(as.matrix(obs[,.(AUROC,AUPRC)])-as.matrix(ex[,.(AUROC,AUPRC)])))
 }
 stopifnot(maxdiff<1e-10)
 }
 list(metrics=ms,diagnostics=diag,sentinel_old_max_difference=maxdiff,predictions=if(save)pred else NULL,coefficients=if(save)rbindlist(coefs)else NULL)
}
point<-run_new(save=TRUE,verify_old=TRUE);cat('POINT\n');print(point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=population]);print(point$diagnostics)
cat('Old point sentinel maxdifference',point$sentinel_old_max_difference,'\n');flush.console()
statefile<-file.path(out,'analysis_state.rds');boots<-list()
if(file.exists(statefile)){s<-readRDS(statefile);stopifnot(identical(s$config,config),identical(s$input_hashes,input_hashes));boots<-s$bootstrap}
save_state<-function()saveRDS(list(config=config,input_hashes=input_hashes,participant_ids=ph$Sample_ID,folds=folds,point=point,bootstrap=boots,
 baseline_state=oldpath,baseline_state_md5=unname(tools::md5sum(oldpath)),weights=weights,beta=beta,session=sessionInfo()),statefile)
save_state()
boot_one<-function(bb){set.seed(seed+bb*101L);ii<-unlist(lapply(unique(strata),function(gr){z<-which(strata==gr);sample(z,length(z),replace=TRUE)}));freq<-tabulate(ii,nbins=N)
 tryCatch({z<-run_new(freq,verify_old=bb==1L,old_id=if(bb==1L)bb else NULL)
 list(id=bb,summary=z$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)],diagnostics=z$diagnostics,sentinel_old_max_difference=z$sentinel_old_max_difference)
 },error=function(e)list(id=bb,error=conditionMessage(e)))
}
remaining<-setdiff(seq_len(B),vapply(boots,function(z)z$id,integer(1)));started<-proc.time()[3]
for(start in seq(1,max(1,length(remaining)),by=40L)){
 if(!length(remaining))break
 ids<-remaining[start:min(start+39L,length(remaining))]
 batch<-if(workers>1L)parallel::mclapply(ids,boot_one,mc.cores=workers,mc.set.seed=FALSE)else lapply(ids,boot_one)
 boots<-c(boots,batch);save_state();fail<-sum(vapply(boots,function(z)!is.null(z$error),logical(1)))
 cat('BOOTSTRAP',length(boots),'of',B,'elapsed',round(proc.time()[3]-started,1),'failures',fail,'\n');flush.console();if(fail)stop('Do not omit failed replicates')
}
stopifnot(length(boots)==B,!any(vapply(boots,function(z)!is.null(z$error),logical(1))),setequal(vapply(boots,function(z)z$id,integer(1)),seq_len(B)),
 all(tools::md5sum(names(input_hashes))==input_hashes))
oldboot<-rbindlist(lapply(old$bootstrap,function(z)copy(z$summary)[,bootstrap:=z$id]));newboot<-rbindlist(lapply(boots,function(z)copy(z$summary)[,bootstrap:=z$id]))
pt<-point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC),AUROC_split_min=min(AUROC),AUROC_split_max=max(AUROC),AUPRC_split_min=min(AUPRC),AUPRC_split_max=max(AUPRC)),by=population]
perf<-list();dr<-list()
for(pop in popnames)for(met in c('AUROC','AUPRC')){
 z<-pt[population==pop][[met]];vals<-newboot[population==pop][[met]];qs<-quantile(vals,c(.025,.975))
 perf[[length(perf)+1L]]<-data.table(population=pop,model='cadd25',metric=met,CV=z,split_min=pt[population==pop][[paste0(met,'_split_min')]],split_max=pt[population==pop][[paste0(met,'_split_max')]],
 CI_basic_lower=max(0,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,bootstrap_success=B)
 for(ref in c('common','pathways')){
 a<-newboot[population==pop];b<-oldboot[population==pop & model==ref];b<-b[match(a$bootstrap,bootstrap)];stopifnot(identical(a$bootstrap,b$bootstrap),nrow(a)==B)
 oldpoint<-old$point$metrics[population==pop & model==ref][[met]];d<-z-mean(oldpoint);dv<-a[[met]]-b[[met]];qq<-quantile(dv,c(.025,.975));ee<-dv-d;k<-min(sum(ee<=d),sum(ee>=d))
 dr[[length(dr)+1L]]<-data.table(population=pop,comparison=paste('cadd25 minus',ref),metric=met,role='Item6_CADD25_exploratory_extension',delta=d,
 CI_basic_lower=max(-1,2*d-qq[2]),CI_basic_upper=min(1,2*d-qq[1]),CI_percentile_lower=qq[1],CI_percentile_upper=qq[2],bootstrap_bias=mean(dv)-d,
 P_bootstrap_centered_2s=min(1,2*(k+1)/(B+1)),P_MCSE_approx=2*sqrt((k/B)*(1-k/B)/B),bootstrap_success=B,P_Holm_Item6_16=NA_real_)
 }
}
performance<-rbindlist(list(fread('analyses/variant_masks/performance_summary.tsv'),rbindlist(perf)),use.names=TRUE)
diffs<-rbindlist(list(fread('analyses/variant_masks/paired_model_differences.tsv'),rbindlist(dr)),use.names=TRUE,fill=TRUE)
formal<-which(!is.na(diffs$P_bootstrap_centered_2s));stopifnot(nrow(performance)==24L,nrow(diffs)==28L,length(formal)==24L)
diffs[formal,P_Holm_Item6_24:=p.adjust(P_bootstrap_centered_2s,'holm')]
fwrite(performance,file.path(out,'performance_summary.tsv'),sep='\t',na='NA');fwrite(diffs,file.path(out,'paired_model_differences.tsv'),sep='\t',na='NA')
save_state();cat('FINAL CADD25\n');print(performance[model=='cadd25']);print(diffs[grepl('cadd25',comparison)]);cat('COMPLETE1000pairednew-modelrefits; oldinputs/fitsunchanged;expandedHolm24\n')
