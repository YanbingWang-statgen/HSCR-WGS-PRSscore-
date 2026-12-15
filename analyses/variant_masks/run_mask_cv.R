source('scripts/scoring.R')
# Item 6 fixed functional masks; definitions locked before point prediction or bootstrap.
suppressPackageStartupMessages({library(data.table);library(pROC);library(PRROC)})
args <- commandArgs(trailingOnly=TRUE)
B <- if(length(args)) as.integer(args[1]) else 1000L
workers <- if(length(args)>1) as.integer(args[2]) else 4L
mode <- if(length(args)>2) args[3] else 'full'
stopifnot(B==1000L,workers>=1L,mode %in% c('point','full'))
out <- 'analyses/variant_masks';dir.create(out,showWarnings=FALSE)
setDTthreads(1);options(warn=1)
seed <- 20261108L;K <- 5L;rep_n <- 10L

# Reuse only the locked fitting function, never execute the old script's writes.
source_file <- 'analyses/primary_cv/run_cv.R'
exprs <- as.list(parse(file=source_file))
fit_expr <- Filter(function(e)is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('fit_one')),exprs)
stopifnot(length(fit_expr)==1L)
eval(fit_expr[[1]],envir=.GlobalEnv)
baseline <- readRDS('analyses/primary_cv/analysis_state.rds')
stopifnot(baseline$seed==seed,length(baseline$bootstrap)==B,
          !any(vapply(baseline$bootstrap,function(z)!is.null(z$error),logical(1))))
stopifnot(all(tools::md5sum(names(baseline$input_hashes))==baseline$input_hashes))

ph <- fread('pheno1033_prs.saige.tca.ped');setorder(ph,Sample_ID)
ar <- fread('all1033wgs.prs.csv');ar <- ar[match(ph$Sample_ID,Sample_ID)]
gb <- fread(file.path(out,'mask_burdens.tsv'));gb <- gb[match(ph$Sample_ID,Sample_ID)]
N <- nrow(ph);y <- as.integer(ph$SL-1L)
strata <- ifelse(ph$Pheno=='0','Control',as.character(ph$Pheno));long <- strata!='Short'
stopifnot(N==1033L,!anyDuplicated(ph$Sample_ID),
          identical(as.character(ph$Sample_ID),as.character(ar$Sample_ID)),
          identical(as.character(ph$Sample_ID),as.character(gb$Sample_ID)),
          all(y==as.integer(strata!='Control')),all(y==gb$y),all(strata==gb$group),
          all(ar$SL==ph$SL),max(abs(ar$PC1-ph$PC1))<1e-10,max(abs(ar$PC2-ph$PC2))<1e-10,
          max(abs(gb$PC1-ph$PC1))<1e-10,max(abs(gb$PC2-ph$PC2))<1e-10)
weights <- trained_weights()
scorecols <- c(RET='RET_prs.SLC',EDNRB='EDNRB_prs.SLC',TF='other_prs.SLC',NRG1='NRG1_prs.SLC')
burden <- sapply(names(scorecols),function(path){
  z <- (ar[[scorecols[path]]]-min(ar[[scorecols[path]]]))*2/historical_scales[path]
  stopifnot(max(abs(z-round(z)))<1e-8);round(z)
})
original <- as.matrix(gb[,paste0('original_',names(weights)),with=FALSE])
colnames(original) <- names(weights)
stopifnot(isTRUE(all.equal(unname(burden),unname(original),check.attributes=FALSE)),sum(gb$EDNRB_deletion)==3L)
pooling <- rowSums(burden)
stopifnot(all(pooling==gb$original_pooled))

vc <- function(d)setdiff(names(d),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))
a <- fread('comvar.SLC.raw');b <- fread('common.var.new/4_96509169/rs6532569.raw')
a <- merge(a[,c('IID',vc(a)),with=FALSE],b[,c('IID',vc(b)),with=FALSE],by='IID')
a <- a[match(ph$Sample_ID,IID)];v <- vc(a);g <- as.matrix(a[,..v])
w <- fread('full.meta.11snps.txt');w <- w[match(sub('_.*','',v),MarkerName)]
stopifnot(identical(as.character(a$IID),as.character(ph$Sample_ID)),ncol(g)==11L,
          !anyNA(w$MarkerName),all(toupper(w$Allele1)==sub('.*_','',v)),all(g[!is.na(g)]%in%0:2))
beta <- w$Effect;kk <- which(w$MarkerName=='4:96509169')
stopifnot(length(kk)==1L,beta[kk]==.2909,!anyNA(g[,kk]));beta[kk] <- -.2909; beta <- s8_beta(v)
stopifnot(identical(weights,baseline$weights),identical(beta,baseline$beta))

# Verify sample alignment by recreating the original partitions, then use the saved folds.
set.seed(seed);recreated <- matrix(NA_integer_,N,rep_n)
for(rr in seq_len(rep_n))for(gr in unique(strata)){
  ii <- which(strata==gr);recreated[ii,rr] <- sample(rep(seq_len(K),length.out=length(ii)))
}
stopifnot(identical(recreated,baseline$folds));folds <- baseline$folds
anchors <- c('common','pooled','pathways')
variants <- c('cadd20','plof_only')
modelnames <- c(anchors,variants);popnames <- c('all_global','Long_global')
variant_burdens <- setNames(lapply(variants,function(mod){
  z <- as.matrix(gb[,paste0(mod,'_',names(weights)),with=FALSE]);colnames(z) <- names(weights)
  stopifnot(all(is.finite(z)),all(z>=0),all(z==round(z)),all(z<=burden))
  z
}),variants)
stopifnot(all(variant_burdens$plof_only<=variant_burdens$cadd20))
variant_weights <- setNames(rep(list(weights),length(variants)),variants)

inputs <- c('pheno1033_prs.saige.tca.ped','all1033wgs.prs.csv','comvar.SLC.raw',
            'common.var.new/4_96509169/rs6532569.raw','full.meta.11snps.txt',
            'analyses/discovery_summary/deliverables/Discovery_variant_counts.tsv',
            'analyses/primary_cv/analysis_state.rds',source_file,
            file.path(out,c('mask_burdens.tsv','mask_metadata.json','mask_variant_manifest.tsv','hc_lof_feasibility.json','run_mask_cv.R')))
input_hashes <- tools::md5sum(inputs)
stopifnot(!anyNA(input_hashes))
config <- list(B=B,seed=seed,K=K,rep_n=rep_n,modelnames=modelnames,popnames=popnames,
               shared_fallback='all_five_including_pooled_anchor',holm_family=16L,parallel_backend='fork',
               masks=c(original='historical pLoF/splice plus missense CADD>15',
                       cadd20='same predicted LoF/splice plus missense CADD>=20',
                       plof_only='predicted stopgain/canonical splice only; not HC-LoF'),
               EDNRB_deletions='same three separately recorded deletion units in every mask',
               mask_scope='subsets of the original 179 SNV columns; no genome-wide reselection')

make_features <- function(train,freq){
  wf <- freq[train];den <- sum(wf)
  pg <- colSums(g[train,,drop=FALSE]*wf,na.rm=TRUE)/(2*den);gg <- g
  for(j in seq_len(ncol(gg)))gg[is.na(gg[,j]),j] <- pg[j]
  common <- drop(sweep(gg,2,2*pg,'-')%*%beta/2)
  base <- cbind('(Intercept)'=1,PC1=ph$PC1,PC2=ph$PC2,common=common)
  means <- colSums(burden[train,,drop=FALSE]*wf)/den
  sc <- sweep(sweep(burden,2,means,'-'),2,weights/2,'*')
  ans <- list(common=base,pooled=cbind(base,pooled_burden=pooling),pathways=cbind(base,sc))
  for(mod in variants){
    bb <- variant_burdens[[mod]];ww <- variant_weights[[mod]]
    mm <- colSums(bb[train,,drop=FALSE]*wf)/den
    ss <- sweep(sweep(bb,2,mm,'-'),2,ww/2,'*')
    ans[[mod]] <- cbind(base,ss)
  }
  ans
}
fit_group <- function(features,train,freq){
  ml <- lapply(features,fit_one,train=train,freq=freq)
  unstable <- vapply(ml,function(z)z$unstable,logical(1))
  legacy <- any(unstable[anchors]);joint <- any(unstable)
  fits <- if(joint)lapply(features,fit_one,train=train,freq=freq,firth=TRUE)else ml
  old <- if(legacy)fits[anchors]else ml[anchors]
  list(fits=fits,old=old,legacy_mask=legacy,joint_mask=joint,ml_unstable=unstable)
}
metrics <- function(pred,idx,freq){
  iii <- rep(idx,times=freq[idx]);yy <- y[iii];scores <- pred[iii]
  stopifnot(any(yy==0),any(yy==1),all(is.finite(scores)))
  c(AUROC=as.numeric(pROC::auc(pROC::roc(yy,scores,levels=c(0,1),direction='<',quiet=TRUE))),
    AUPRC=PRROC::pr.curve(scores.class0=scores[yy==1],scores.class1=scores[yy==0])$auc.integral)
}
summarize_metrics <- function(pred,freq,names_used){
  res <- vector('list',rep_n*length(popnames)*length(names_used));ix <- 0L
  for(rr in seq_len(rep_n))for(pop in popnames)for(mod in names_used){
    idx <- if(pop=='all_global')seq_len(N)else which(long)
    mt <- metrics(pred[,rr,mod],idx,freq);ix <- ix+1L
    res[[ix]] <- data.table(repetition=rr,population=pop,model=mod,AUROC=mt[1],AUPRC=mt[2])
  }
  rbindlist(res)
}
run_cv <- function(freq=rep(1L,N),save_predictions=FALSE){
  pred <- array(NA_real_,c(N,rep_n,length(modelnames)),dimnames=list(NULL,NULL,modelnames))
  oldpred <- array(NA_real_,c(N,rep_n,length(anchors)),dimnames=list(NULL,NULL,anchors))
  mask <- matrix(FALSE,rep_n,K);oldmask <- mask
  modeldiag <- data.table(model=modelnames,firth_fits=0L,rank_removed_terms=0L,warnings=0L,unstable_ML_fits=0L)
  coeffs <- list()
  for(rr in seq_len(rep_n))for(ff in seq_len(K)){
    tr <- which(folds[,rr]!=ff & freq>0);te <- which(folds[,rr]==ff)
    fg <- fit_group(make_features(tr,freq),tr,freq)
    mask[rr,ff] <- fg$joint_mask;oldmask[rr,ff] <- fg$legacy_mask
    for(mod in modelnames){
      ft <- fg$fits[[mod]];pred[te,rr,mod] <- ft$pred[te]
      j <- match(mod,modelnames)
      modeldiag[j,`:=`(firth_fits=firth_fits+as.integer(ft$firth),rank_removed_terms=rank_removed_terms+ft$removed,
                       warnings=warnings+ft$warnings,unstable_ML_fits=unstable_ML_fits+as.integer(fg$ml_unstable[mod]))]
      if(save_predictions)coeffs[[length(coeffs)+1L]] <- data.table(repetition=rr,fold=ff,model=mod,
          term=names(ft$coef),coefficient=unname(ft$coef),firth=ft$firth)
    }
    for(mod in anchors)oldpred[te,rr,mod] <- fg$old[[mod]]$pred[te]
  }
  stopifnot(!anyNA(pred),!anyNA(oldpred),all(!oldmask|mask))
  ms <- summarize_metrics(pred,freq,modelnames);oldms <- summarize_metrics(oldpred,freq,anchors)
  list(metrics=ms,legacy_summary=oldms[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)],
       model_diagnostics=modeldiag,joint_fallback_mask=mask,legacy_fallback_mask=oldmask,
       diagnostics=c(firth_fits=sum(modeldiag$firth_fits),rank_removed_terms=sum(modeldiag$rank_removed_terms),
                     warnings=sum(modeldiag$warnings),joint_fallback_folds=sum(mask),legacy_fallback_folds=sum(oldmask),
                     added_fallback_folds=sum(mask&!oldmask)),
       predictions=if(save_predictions)pred else NULL,legacy_predictions=if(save_predictions)oldpred else NULL,
       coefficients=if(save_predictions)rbindlist(coeffs)else NULL)
}
compare_legacy <- function(observed,expected){
  expected <- expected[population %in% popnames & model %in% anchors]
  setorderv(observed,c('population','model'));setorderv(expected,c('population','model'))
  stopifnot(identical(observed[,.(population,model)],expected[,.(population,model)]))
  d <- max(abs(as.matrix(observed[,.(AUROC,AUPRC)])-as.matrix(expected[,.(AUROC,AUPRC)])))
  stopifnot(d<1e-10);d
}

cat('INPUTS VERIFIED:179 original SNPs; two fixed mask subsets;1033 participants; fixed5x10folds; five-model shared fallback\n');flush.console()
point <- run_cv(save_predictions=TRUE)
basepoint <- baseline$point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)]
point$legacy_metric_max_difference <- compare_legacy(copy(point$legacy_summary),copy(basepoint))
point$legacy_prediction_max_difference <- max(abs(point$legacy_predictions-baseline$point$predictions[,,,"global"]))
stopifnot(point$legacy_prediction_max_difference<1e-10)
pt <- point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC),
  AUROC_split_min=min(AUROC),AUROC_split_max=max(AUROC),AUPRC_split_min=min(AUPRC),AUPRC_split_max=max(AUPRC)),by=.(population,model)]
fwrite(point$metrics,file.path(out,'cv_repeat_metrics.tsv'),sep='\t')
fwrite(point$model_diagnostics,file.path(out,'point_fit_diagnostics.tsv'),sep='\t')
cat('POINT PERFORMANCE\n');print(pt);cat('POINT DIAGNOSTICS\n');print(point$diagnostics);flush.console()

statefile <- file.path(out,'analysis_state.rds');boots <- list()
if(file.exists(statefile)){
  previous <- readRDS(statefile)
  stopifnot(identical(previous$config,config),identical(previous$input_hashes,input_hashes),identical(previous$folds,folds))
  boots <- previous$bootstrap
  stopifnot(!anyDuplicated(vapply(boots,function(z)z$id,integer(1))))
}
save_state <- function(){
  saveRDS(list(config=config,input_hashes=input_hashes,participant_ids=ph$Sample_ID,folds=folds,
               point=point,bootstrap=boots,weights=weights,beta=beta,session=sessionInfo()),statefile)
}
save_state()
if(mode=='point'){cat('POINT-ONLY stage complete; full inference requires1000bootstrap resamples.\n');quit(status=0)}

boot_one <- function(bb){
  set.seed(seed+bb*101L)
  ids <- unlist(lapply(unique(strata),function(gr){ii<-which(strata==gr);sample(ii,length(ii),replace=TRUE)}))
  freq <- tabulate(ids,nbins=N)
  tryCatch({
    z <- run_cv(freq)
    oldexpected <- baseline$bootstrap[[match(bb,vapply(baseline$bootstrap,function(t)t$id,integer(1)))]]$summary
    olddiff <- compare_legacy(copy(z$legacy_summary),copy(oldexpected))
    list(id=bb,summary=z$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)],
         diagnostics=z$diagnostics,model_diagnostics=z$model_diagnostics,
         joint_fallback_mask=z$joint_fallback_mask,legacy_fallback_mask=z$legacy_fallback_mask,
         legacy_metric_max_difference=olddiff)
  },error=function(e)list(id=bb,error=conditionMessage(e)))
}
remaining <- setdiff(seq_len(B),vapply(boots,function(z)z$id,integer(1)))
if(workers>1L)stopifnot(.Platform$OS.type=='unix')
started <- proc.time()[3]
for(start in seq(1,max(1,length(remaining)),by=20L)){
  if(!length(remaining))break
  ids <- remaining[start:min(start+19L,length(remaining))]
  # Each replicate sets its own fixed seed; fork workers avoid local server sockets.
  batch <- if(workers>1L)parallel::mclapply(ids,boot_one,mc.cores=workers,mc.set.seed=FALSE)else lapply(ids,boot_one)
  boots <- c(boots,batch);save_state()
  failures <- sum(vapply(boots,function(z)!is.null(z$error),logical(1)))
  cat('BOOTSTRAP',length(boots),'of',B,'elapsed',round(proc.time()[3]-started,1),'seconds; failures',failures,'\n');flush.console()
  if(failures)stop('A bootstrap replicate failed; no failed resamples may be omitted.')
}
stopifnot(length(boots)==B,!any(vapply(boots,function(z)!is.null(z$error),logical(1))),
          setequal(vapply(boots,function(z)z$id,integer(1)),seq_len(B)),
          all(tools::md5sum(names(input_hashes))==input_hashes))
bootlong <- rbindlist(lapply(boots,function(z)copy(z$summary)[,bootstrap:=z$id]))
results <- list()
for(i in seq_len(nrow(pt)))for(met in c('AUROC','AUPRC')){
  row <- pt[i];vals <- bootlong[population==row$population & model==row$model][[met]]
  stopifnot(length(vals)==B,all(is.finite(vals)));z <- row[[met]];qs <- quantile(vals,c(.025,.975))
  results[[length(results)+1L]] <- data.table(population=row$population,model=row$model,metric=met,CV=z,
    split_min=row[[paste0(met,'_split_min')]],split_max=row[[paste0(met,'_split_max')]],
    CI_basic_lower=max(0,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),
    CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,bootstrap_success=B)
}
performance <- rbindlist(results);fwrite(performance,file.path(out,'performance_summary.tsv'),sep='\t')
comparisons <- c(lapply(variants,function(m)c(m,'common')),lapply(variants,function(m)c(m,'pathways')),list(c('pathways','common')))
dr <- list()
for(pop in popnames)for(cp in comparisons)for(met in c('AUROC','AUPRC')){
  z <- pt[population==pop & model==cp[1]][[met]]-pt[population==pop & model==cp[2]][[met]]
  aa <- bootlong[population==pop & model==cp[1]];bb <- bootlong[population==pop & model==cp[2]]
  bb <- bb[match(aa$bootstrap,bootstrap)];stopifnot(identical(aa$bootstrap,bb$bootstrap),nrow(aa)==B)
  vals <- aa[[met]]-bb[[met]];qs <- quantile(vals,c(.025,.975))
  formal <- cp[1]!='pathways';ee <- vals-z;k <- min(sum(ee<=z),sum(ee>=z))
  pv <- if(formal)min(1,2*(k+1)/(B+1))else NA_real_
  dr[[length(dr)+1L]] <- data.table(population=pop,comparison=paste(cp,collapse=' minus '),metric=met,
    role=if(formal)'Item6_mask_analysis'else'baseline_context_no_new_test',delta=z,
    CI_basic_lower=max(-1,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),
    CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,
    P_bootstrap_centered_2s=pv,P_MCSE_approx=if(formal)2*sqrt((k/B)*(1-k/B)/B)else NA_real_,bootstrap_success=B)
}
differences <- rbindlist(dr)
stopifnot(nrow(differences)==20L,sum(!is.na(differences$P_bootstrap_centered_2s))==16L)
differences[role=='Item6_mask_analysis',P_Holm_Item6_16:=p.adjust(P_bootstrap_centered_2s,'holm')]
fwrite(differences,file.path(out,'paired_model_differences.tsv'),sep='\t',na='NA')
diagrows <- rbindlist(lapply(boots,function(z)data.table(bootstrap=z$id,
  joint_fallback_folds=unname(z$diagnostics['joint_fallback_folds']),
  legacy_fallback_folds=unname(z$diagnostics['legacy_fallback_folds']),
  added_fallback_folds=unname(z$diagnostics['added_fallback_folds']),
  firth_fits=unname(z$diagnostics['firth_fits']),rank_removed_terms=unname(z$diagnostics['rank_removed_terms']),
  warnings=unname(z$diagnostics['warnings']),legacy_metric_max_difference=z$legacy_metric_max_difference)))
fwrite(diagrows,file.path(out,'bootstrap_diagnostics.tsv'),sep='\t')
save_state()
cat('FINAL MASK-MODEL PERFORMANCE\n');print(performance[model %in% c('common','pathways',variants)])
cat('FINAL PAIRED DIFFERENCES\n');print(differences)
cat('DIAGNOSTICS\n');print(diagrows[,lapply(.SD,max),.SDcols=setdiff(names(diagrows),'bootstrap')])
cat('COMPLETE:1000 successful full-refit paired bootstrap resamples; original analyses unchanged.\n')
