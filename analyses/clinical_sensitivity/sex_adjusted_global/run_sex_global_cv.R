source('scripts/scoring.R')
suppressPackageStartupMessages({library(data.table);library(pROC);library(PRROC)})
# Set before R starts to prevent OpenMP/OpenBLAS fork deadlock on macOS.
stopifnot(Sys.getenv('OPENBLAS_NUM_THREADS')=='1',Sys.getenv('OMP_NUM_THREADS')=='1')
args <- commandArgs(trailingOnly=TRUE)
B <- if(length(args))as.integer(args[1])else 4999L
workers <- if(length(args)>1L)as.integer(args[2])else 4L
mode <- if(length(args)>2L)args[3]else 'full'
stopifnot(B==4999L,workers>=1L,mode %in% c('point','full'))
out <- 'analyses/clinical_sensitivity/sex_adjusted_global';dir.create(out,showWarnings=FALSE,recursive=TRUE)
setDTthreads(1);options(warn=1)
seed <- 20261127L;K <- 5L;rep_n <- 10L
source_file <- 'analyses/primary_cv/run_cv.R'
exprs <- as.list(parse(file=source_file))
fit_expr <- Filter(function(e)is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('fit_one')),exprs)
stopifnot(length(fit_expr)==1L);eval(fit_expr[[1]],envir=.GlobalEnv)
baseline <- readRDS('analyses/primary_cv/analysis_state.rds')
legacy_snp_raw <- 'common.var.new/4_96509169/rs6532569.raw'
common_prefix <- tempfile('item7_verified_rs6532569_')
stopifnot(nzchar(Sys.which('plink')),
  system2(Sys.which('plink'),c('--bfile','common.var.new/4_96509169/4_96509169','--recode','A','--silent','--out',common_prefix))==0L)
common_raw <- paste0(common_prefix,'.raw')
# This historical RAW is an iCloud placeholder. Regeneration is byte-identical
# to its saved original MD5, and does not modify the historical file.
stopifnot(unname(tools::md5sum(common_raw))==unname(baseline$input_hashes[legacy_snp_raw]))
hash_inputs <- function(paths){
  readable <- paths;readable[readable==legacy_snp_raw] <- common_raw
  z <- tools::md5sum(readable);names(z) <- paths;z
}
stopifnot(baseline$seed==20261108L,length(baseline$bootstrap)==1000L,
          all(hash_inputs(names(baseline$input_hashes))==baseline$input_hashes))
ph <- fread('pheno1033_prs.saige.tca.ped');setorder(ph,Sample_ID)
ar <- fread('all1033wgs.prs.csv');ar <- ar[match(ph$Sample_ID,Sample_ID)]
cl <- fread('analyses/clinical_sensitivity/clinical_status_discovery.tsv');cl <- cl[match(ph$Sample_ID,iid)]
N <- nrow(ph);y <- as.integer(ph$SL-1L)
strata <- ifelse(ph$Pheno=='0','Control',as.character(ph$Pheno));long <- strata!='Short'
stopifnot(N==1033L,!anyDuplicated(ph$Sample_ID),
          identical(as.character(ph$Sample_ID),as.character(ar$Sample_ID)),
          identical(as.character(ph$Sample_ID),as.character(cl$iid)),
          all(strata==cl$subtype),all(y==as.integer(strata!='Control')),
          all(ar$SL==ph$SL),max(abs(ar$PC1-ph$PC1))<1e-10,max(abs(ar$PC2-ph$PC2))<1e-10,
          all(cl[strata=='Long',syndromic_status]=='negative'),
          all(grepl('assumption',cl[strata=='Long',syndromic_status_basis],ignore.case=TRUE)))
syndromic <- cl$syndromic_status=='positive' & strata!='Control'
stopifnot(sum(syndromic)==23L,all(strata[syndromic]=='Short'),
          sum(cl$iid=='C708C' & syndromic)==1L)
male <- ifelse(cl$sex=='male',1,ifelse(cl$sex=='female',0,NA_real_))
stopifnot(all(is.finite(male[strata!='Long'])),all(is.na(male[strata=='Long'])))
recovered <- fread('analyses/clinical_sensitivity/Long_TCA_sex_recovered.tsv')
ped <- fread('meta/1033WGS.SLcase.ped',header=FALSE)
stopifnot(nrow(ped)==N,ncol(ped)==6L,!anyDuplicated(ped$V2),nrow(recovered)==97L,!anyDuplicated(recovered$iid))
ped <- ped[match(ph$Sample_ID,V2)]
stopifnot(identical(as.character(ped$V2),as.character(ph$Sample_ID)),all(ped$V6==y),
  all(ped$V5[strata!='Long']==ifelse(male[strata!='Long']==1,1L,2L)))
ri <- match(ph$Sample_ID[strata=='Long'],recovered$iid)
stopifnot(!anyNA(ri),all(ped$V5[strata=='Long']==recovered$sex_code[ri]))
male[strata=='Long'] <- ifelse(ped$V5[strata=='Long']==1,1,ifelse(ped$V5[strata=='Long']==2,0,NA_real_))
sex_complete <- is.finite(male)
stopifnot(sum(sex_complete)==1030L,sum(male[strata=='Long']==1,na.rm=TRUE)==40L,
  sum(male[strata=='Long']==0,na.rm=TRUE)==54L,
  setequal(ph$Sample_ID[!sex_complete],c('HK192C','HK194C','HK87C')))
cl[,sex_recovered:=ifelse(is.na(male),'unknown',ifelse(male==1,'male','female'))]
weights <- trained_weights()
scorecols <- c(RET='RET_prs.SLC',EDNRB='EDNRB_prs.SLC',TF='other_prs.SLC',NRG1='NRG1_prs.SLC')
burden <- sapply(names(scorecols),function(path){
  z <- (ar[[scorecols[path]]]-min(ar[[scorecols[path]]]))*2/historical_scales[path]
  stopifnot(max(abs(z-round(z)))<1e-8);round(z)
})
expected <- fread('analyses/discovery_summary/pathway_counts.tsv')
for(path in names(weights))for(gr in unique(strata)){
  r <- expected[pathway==path & group==gr];ii <- strata==gr
  stopifnot(nrow(r)==1L,sum(ii)==r$n,sum(burden[ii,path]>0)==r$carriers,sum(burden[ii,path])==r$burden_sum)
}
pooling <- rowSums(burden)
vc <- function(d)setdiff(names(d),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))
a <- fread('comvar.SLC.raw');b <- fread(common_raw)
a <- merge(a[,c('IID',vc(a)),with=FALSE],b[,c('IID',vc(b)),with=FALSE],by='IID')
a <- a[match(ph$Sample_ID,IID)];v <- vc(a);g <- as.matrix(a[,..v])
w <- fread('full.meta.11snps.txt');w <- w[match(sub('_.*','',v),MarkerName)]
stopifnot(identical(as.character(a$IID),as.character(ph$Sample_ID)),ncol(g)==11L,
          !anyNA(w$MarkerName),all(toupper(w$Allele1)==sub('.*_','',v)),all(g[!is.na(g)]%in%0:2))
beta <- w$Effect;kk <- which(w$MarkerName=='4:96509169')
stopifnot(length(kk)==1L,beta[kk]==.2909,!anyNA(g[,kk]));beta[kk] <- -.2909; beta <- s8_beta(v)
stopifnot(identical(weights,baseline$weights),identical(beta,baseline$beta))
set.seed(20261108L);recreated <- matrix(NA_integer_,N,rep_n)
for(rr in seq_len(rep_n))for(gr in unique(strata)){
  ii <- which(strata==gr);recreated[ii,rr] <- sample(rep(seq_len(K),length.out=length(ii)))
}
stopifnot(identical(recreated,baseline$folds));folds <- baseline$folds
anchors <- c('common','pooled','pathways')
models_sex <- c(anchors,paste0(anchors,'_sex'))
regimes <- list(
  global_sex_complete=list(eligible=which(sex_complete),models=models_sex,
    eval=list(all_sex_complete_global=which(sex_complete),Long_sex_complete_global=which(long & sex_complete))),
  global_sex_complete_excluding_syndromic=list(eligible=which(sex_complete & !syndromic),models=models_sex,
    eval=list(all_sex_complete_excluding_syndromic_global=which(sex_complete & !syndromic),
              Long_sex_complete_excluding_syndromic_global=which(long & sex_complete))))
stopifnot(length(regimes[[1]]$eligible)==1030L,length(regimes[[2]]$eligible)==1007L,
  length(regimes[[1]]$eval[[2]])==587L,length(regimes[[2]]$eval[[2]])==587L)
bootstrap_strata <- ifelse(strata=='Short',ifelse(syndromic,'Short_syndromic','Short_nonsyndromic'),strata)
stopifnot(identical(as.integer(table(factor(bootstrap_strata[sex_complete],
  levels=c('Control','Short_nonsyndromic','Short_syndromic','Long')))),c(493L,420L,23L,94L)))
inputs <- c('pheno1033_prs.saige.tca.ped','all1033wgs.prs.csv','comvar.SLC.raw',
            'common.var.new/4_96509169/rs6532569.raw','full.meta.11snps.txt',
            'analyses/discovery_summary/pathway_counts.tsv','analyses/primary_cv/analysis_state.rds',source_file,
            paste0('common.var.new/4_96509169/4_96509169',c('.bed','.bim','.fam')),
            'analyses/clinical_sensitivity/clinical_status_discovery.tsv','analyses/clinical_sensitivity/Long_TCA_sex_recovered.tsv',
            'meta/1033WGS.SLcase.ped',file.path(out,'run_sex_global_cv.R'))
input_hashes <- hash_inputs(inputs);stopifnot(!anyNA(input_hashes))
config <- list(B=B,seed=seed,K=K,rep_n=rep_n,regimes=regimes,
  inherited_fold_seed=20261108L,holm_family=32L,
  bootstrap_strata=c('Control','Short_nonsyndromic','Short_syndromic','Long'),
  global_fallback='six_models_with_and_without_sex',
  unknown_sex='three_Long_excluded_from_all_matched_models_without_imputation',
  Long_status='user_directed_non_syndromic_assumption_not_clinically_verified')
make_features <- function(train,freq,sex=FALSE){
  wf <- freq[train];den <- sum(wf)
  pg <- colSums(g[train,,drop=FALSE]*wf,na.rm=TRUE)/(2*den);gg <- g
  for(j in seq_len(ncol(gg)))gg[is.na(gg[,j]),j] <- pg[j]
  common <- drop(sweep(gg,2,2*pg,'-')%*%beta/2)
  base <- cbind('(Intercept)'=1,PC1=ph$PC1,PC2=ph$PC2,common=common)
  means <- colSums(burden[train,,drop=FALSE]*wf)/den
  sc <- sweep(sweep(burden,2,means,'-'),2,weights/2,'*')
  ans <- list(common=base,pooled=cbind(base,pooled_burden=pooling),pathways=cbind(base,sc))
  if(sex)for(mod in anchors)ans[[paste0(mod,'_sex')]] <- cbind(ans[[mod]],male=male)
  ans
}
# All matched global models use identical eligible sex-complete participants.
fit_models <- function(features,train,freq,eligible){
  eligible_features <- lapply(features,function(X){
    X <- X[eligible,,drop=FALSE];stopifnot(all(is.finite(X)));X
  })
  local_fit <- fit_one
  environment(local_fit) <- list2env(list(y=y[eligible]),parent=environment(fit_one))
  local_train <- match(train,eligible);stopifnot(!anyNA(local_train))
  ml <- lapply(eligible_features,local_fit,train=local_train,freq=freq[eligible])
  unstable <- vapply(ml,function(z)z$unstable,logical(1));fallback <- any(unstable)
  fits <- if(fallback)lapply(eligible_features,local_fit,train=local_train,freq=freq[eligible],firth=TRUE)else ml
  fits <- lapply(fits,function(z){p <- rep(NA_real_,N);p[eligible] <- z$pred;z$pred <- p;z})
  list(fits=fits,unstable=unstable,fallback=fallback)
}
metrics <- function(pred,idx,freq){
  iii <- rep(idx,times=freq[idx]);yy <- y[iii];scores <- pred[iii]
  stopifnot(any(yy==0),any(yy==1),all(is.finite(scores)))
  c(AUROC=as.numeric(pROC::auc(pROC::roc(yy,scores,levels=c(0,1),direction='<',quiet=TRUE))),
    AUPRC=PRROC::pr.curve(scores.class0=scores[yy==1],scores.class1=scores[yy==0])$auc.integral)
}
run_cv <- function(freq=rep(1L,N),save_predictions=FALSE){
  results <- list();diag <- list();saved <- list();coefficients <- list()
  for(reg in names(regimes)){
    cfg <- regimes[[reg]];eligible <- cfg$eligible;mods <- cfg$models
    pred <- array(NA_real_,c(N,rep_n,length(mods)),dimnames=list(NULL,NULL,mods))
    md <- data.table(regime=reg,model=mods,firth_fits=0L,unstable_ML_fits=0L,rank_removed_terms=0L,warnings=0L)
    for(rr in seq_len(rep_n))for(ff in seq_len(K)){
      tr <- eligible[folds[eligible,rr]!=ff & freq[eligible]>0]
      te <- eligible[folds[eligible,rr]==ff]
      stopifnot(length(intersect(tr,te))==0L)
      fg <- fit_models(make_features(tr,freq,sex=length(mods)>3L),tr,freq,eligible)
      for(mod in mods){
        ft <- fg$fits[[mod]];pred[te,rr,mod] <- ft$pred[te];j <- match(mod,mods)
        md[j,`:=`(firth_fits=firth_fits+as.integer(ft$firth),unstable_ML_fits=unstable_ML_fits+as.integer(fg$unstable[mod]),
                    rank_removed_terms=rank_removed_terms+ft$removed,warnings=warnings+ft$warnings)]
        if(save_predictions)coefficients[[length(coefficients)+1L]] <- data.table(regime=reg,repetition=rr,fold=ff,model=mod,
          term=names(ft$coef),coefficient=unname(ft$coef),firth=ft$firth)
      }
    }
    stopifnot(!anyNA(pred[eligible,,,drop=FALSE]))
    for(rr in seq_len(rep_n))for(pop in names(cfg$eval))for(mod in mods){
      mt <- metrics(pred[,rr,mod],cfg$eval[[pop]],freq)
      results[[length(results)+1L]] <- data.table(repetition=rr,population=pop,model=mod,AUROC=mt[1],AUPRC=mt[2])
    }
    diag[[length(diag)+1L]] <- md
    if(save_predictions)saved[[reg]] <- pred
  }
  list(metrics=rbindlist(results),diagnostics=rbindlist(diag),
       predictions=if(save_predictions)saved else NULL,
       coefficients=if(save_predictions)rbindlist(coefficients)else NULL)
}
# Reproduce the original global point predictions before analyzing new subsets.
baseline_pred <- array(NA_real_,c(N,rep_n,3L),dimnames=list(NULL,NULL,anchors))
for(rr in seq_len(rep_n))for(ff in seq_len(K)){
  tr <- which(folds[,rr]!=ff);te <- which(folds[,rr]==ff)
  fg <- fit_models(make_features(tr,rep(1L,N)),tr,rep(1L,N),seq_len(N))
  for(mod in anchors)baseline_pred[te,rr,mod] <- fg$fits[[mod]]$pred[te]
}
legacy_difference <- max(abs(baseline_pred-baseline$point$predictions[,,, 'global']))
stopifnot(legacy_difference<1e-10)
cat('INPUT VERIFIED; original global prediction max difference:',legacy_difference,'\n');flush.console()
point <- run_cv(save_predictions=TRUE)
pt <- point$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC),AUROC_split_min=min(AUROC),AUROC_split_max=max(AUROC),
  AUPRC_split_min=min(AUPRC),AUPRC_split_max=max(AUPRC)),by=.(population,model)]
fwrite(point$metrics,file.path(out,'cv_repeat_metrics.tsv'),sep='\t')
fwrite(point$diagnostics,file.path(out,'point_fit_diagnostics.tsv'),sep='\t')
cohort_counts <- rbindlist(lapply(names(regimes),function(reg){
  ii <- regimes[[reg]]$eligible
  rbindlist(lapply(c('ALL','Control','Short','Long'),function(gr){
    jj <- if(gr=='ALL')ii else ii[strata[ii]==gr]
    data.table(regime=reg,group=gr,N=length(jj),cases=sum(y[jj]),syndromic_designated=sum(syndromic[jj]),
      Long_assumed_non_syndromic=sum(strata[jj]=='Long'),male=sum(male[jj]==1,na.rm=TRUE),female=sum(male[jj]==0,na.rm=TRUE),sex_missing=sum(is.na(male[jj])))
  }))
}))
fwrite(cohort_counts,file.path(out,'cohort_counts.tsv'),sep='\t')
burden_counts <- rbindlist(lapply(c('Short_all','Short_syndromic','Short_nonsyndromic','Long','Control'),function(gr){
  ii <- switch(gr,Short_all=which(strata=='Short'),Short_syndromic=which(syndromic),
    Short_nonsyndromic=which(strata=='Short' & !syndromic),Long=which(strata=='Long'),Control=which(strata=='Control'))
  ii <- ii[sex_complete[ii]]
  rbindlist(lapply(names(weights),function(pa)data.table(group=gr,pathway=pa,N=length(ii),carriers=sum(burden[ii,pa]>0),burden_sum=sum(burden[ii,pa]))))
}))
fwrite(burden_counts,file.path(out,'clinical_pathway_counts.tsv'),sep='\t')
cat('POINT PERFORMANCE\n');print(pt);cat('POINT DIAGNOSTICS\n');print(point$diagnostics);flush.console()
statefile <- file.path(out,'analysis_state.rds');boots <- list()
if(file.exists(statefile)){
  previous <- readRDS(statefile)
  stopifnot(identical(previous$config,config),identical(previous$input_hashes,input_hashes),identical(previous$folds,folds))
  boots <- previous$bootstrap
  stopifnot(!anyDuplicated(vapply(boots,function(z)z$id,integer(1))))
}
save_state <- function(){saveRDS(list(config=config,input_hashes=input_hashes,participant_ids=ph$Sample_ID,folds=folds,
  clinical=cl,point=point,bootstrap=boots,weights=weights,beta=beta,legacy_prediction_max_difference=legacy_difference,session=sessionInfo()),statefile)}
save_state()
if(mode=='point'){cat('POINT ONLY; inference requires the full4999bootstrap run.\n');quit(status=0)}
boot_one <- function(bb){
  set.seed(seed+bb*101L)
  ids <- unlist(lapply(unique(bootstrap_strata),function(gr){ii<-which(bootstrap_strata==gr & sex_complete);sample(ii,length(ii),replace=TRUE)}))
  freq <- tabulate(ids,nbins=N);stopifnot(all(freq[!sex_complete]==0L))
  tryCatch({z<-run_cv(freq);list(id=bb,summary=z$metrics[,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC)),by=.(population,model)],diagnostics=z$diagnostics)},
    error=function(e)list(id=bb,error=conditionMessage(e)))
}
remaining <- setdiff(seq_len(B),vapply(boots,function(z)z$id,integer(1)))
started <- proc.time()[3]
for(start in seq(1,max(1,length(remaining)),by=20L)){
  if(!length(remaining))break
  ids <- remaining[start:min(start+19L,length(remaining))]
  batch <- if(workers>1L)parallel::mclapply(ids,boot_one,mc.cores=workers,mc.set.seed=FALSE)else lapply(ids,boot_one)
  boots <- c(boots,batch);save_state()
  failed <- sum(vapply(boots,function(z)!is.null(z$error),logical(1)))
  cat('BOOTSTRAP',length(boots),'of',B,'elapsed',round(proc.time()[3]-started,1),'seconds; failures',failed,'\n');flush.console()
  if(failed)stop('A bootstrap failed; no failed resample may be omitted.')
}
stopifnot(length(boots)==B,!any(vapply(boots,function(z)!is.null(z$error),logical(1))),
          setequal(vapply(boots,function(z)z$id,integer(1)),seq_len(B)),all(hash_inputs(names(input_hashes))==input_hashes))
bootlong <- rbindlist(lapply(boots,function(z)copy(z$summary)[,bootstrap:=z$id]))
res <- list()
for(i in seq_len(nrow(pt)))for(met in c('AUROC','AUPRC')){
  row <- pt[i];vals <- bootlong[population==row$population & model==row$model][[met]]
  stopifnot(length(vals)==B,all(is.finite(vals)));z <- row[[met]];qs <- quantile(vals,c(.025,.975))
  res[[length(res)+1L]] <- data.table(population=row$population,model=row$model,metric=met,CV=z,
    split_min=row[[paste0(met,'_split_min')]],split_max=row[[paste0(met,'_split_max')]],
    CI_basic_lower=max(0,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),
    CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,bootstrap_success=B)
}
performance <- rbindlist(res);fwrite(performance,file.path(out,'performance_summary.tsv'),sep='\t')
comparisons <- list()
for(pop in unlist(lapply(regimes,function(z)names(z$eval))))for(cp in list(
  c('pathways','common','rare_increment_without_sex'),c('pathways_sex','common_sex','rare_increment_with_sex'),
  c('common_sex','common','sex_increment_common'),c('pathways_sex','pathways','sex_increment_pathways')))
  comparisons[[length(comparisons)+1L]] <- list(population=pop,a=cp[1],b=cp[2],question=cp[3])
dr <- list()
for(cp in comparisons)for(met in c('AUROC','AUPRC')){
  z <- pt[population==cp$population & model==cp$a][[met]]-pt[population==cp$population & model==cp$b][[met]]
  aa <- bootlong[population==cp$population & model==cp$a];bb <- bootlong[population==cp$population & model==cp$b]
  bb <- bb[match(aa$bootstrap,bootstrap)];stopifnot(identical(aa$bootstrap,bb$bootstrap))
  vals <- aa[[met]]-bb[[met]];qs <- quantile(vals,c(.025,.975));ee <- vals-z
  k <- min(sum(ee<=z),sum(ee>=z));pv <- min(1,2*(k+1)/(B+1))
  dr[[length(dr)+1L]] <- data.table(population=cp$population,comparison=paste(cp$a,'minus',cp$b),question=cp$question,
    metric=met,delta=z,CI_basic_lower=max(-1,2*z-qs[2]),CI_basic_upper=min(1,2*z-qs[1]),
    CI_percentile_lower=qs[1],CI_percentile_upper=qs[2],bootstrap_bias=mean(vals)-z,
    P_bootstrap_centered_2s=pv,P_MCSE_approx=2*sqrt((k/B)*(1-k/B)/B),bootstrap_success=B)
}
differences <- rbindlist(dr);stopifnot(nrow(differences)==32L)
differences[,P_Holm_Item7_global_sex_32:=p.adjust(P_bootstrap_centered_2s,'holm')]
fwrite(differences,file.path(out,'paired_model_differences.tsv'),sep='\t')
diagnostics <- rbindlist(lapply(boots,function(z)copy(z$diagnostics)[,bootstrap:=z$id]))
fwrite(diagnostics,file.path(out,'bootstrap_diagnostics.tsv'),sep='\t');save_state()
cat('FINAL PERFORMANCE\n');print(performance);cat('FINAL PAIRED DIFFERENCES\n');print(differences)
cat('COMPLETE:4999successful full-refit paired resamples; prior analyses unchanged.\n')
