source('scripts/scoring.R')
suppressPackageStartupMessages({library(data.table);library(pROC);library(PRROC)})
# Run from the project root. Only this analysis output directory is written.
args <- commandArgs(trailingOnly=TRUE)
B <- if(length(args)) as.integer(args[1]) else 1000L
out <- if(length(args)>1) args[2] else 'analyses/training_transfer'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
setDTthreads(1); options(warn=1)
seed <- 20261108L
vc <- function(x)setdiff(names(x),c('FID','IID','PAT','MAT','SEX','PHENOTYPE'))

# Reconstruct the readable Jan13 genotype specification. Identical retained
# GDNF and EDNRB columns are read from the documented Jan5 copies.
paths <- list(RET=c('GDNF','GFRA1','RET','NRTN'),EDNRB=c('EDN3','EDNRB'),
              TF=c('ZEB2','PHOX2B','SOX10'),NRG1=c('NRG1','NRG3','ERBB2','ERBB3','ERBB4'))
files <- setNames(file.path('replication_Jan13',paste0(unique(unlist(paths)),'.raw')),unique(unlist(paths)))
files[c('GDNF','EDNRB')] <- file.path('replication_Jan5',paste0(c('GDNF','EDNRB'),'.raw'))
raw <- lapply(files,fread)
tp <- fread('replication/rep.pheno.txt'); tc <- fread('replication/comvar10snps.raw')
stopifnot(!anyDuplicated(tp$IID),!anyDuplicated(tc$IID),all(vapply(raw,function(a)!anyDuplicated(a$IID),logical(1))))
ids <- sort(Reduce(intersect,c(list(tp$IID,tc$IID),lapply(raw,`[[`,'IID'))))
tp <- tp[match(ids,IID)]; tc <- tc[match(ids,IID)]
stopifnot(length(ids)==438,!anyDuplicated(ids),sum(tp$S==1)==150,sum(tp$S==0)==288)
yt <- as.integer(tp$S); nt <- length(yt)
tb <- matrix(0,nt,4,dimnames=list(NULL,names(paths)))
manifest <- list()
for(path in names(paths))for(gene in paths[[path]]) {
  a <- raw[[gene]]; a <- a[match(ids,IID)]; cols <- vc(a)
  if(gene=='NRG1')cols <- setdiff(cols,c('chr8_31497672_G_A_A','chr8_31497697_C_G_G','chr8_31497724_T_C_C','chr8_31497883_C_T_T','chr8_32453481_G_T_T'))
  z <- as.matrix(a[,..cols]); stopifnot(!anyNA(z),all(z%in%0:2))
  tb[,path] <- tb[,path]+rowSums(z)
  manifest[[gene]] <- data.table(pathway=path,gene=gene,variant=cols,input=files[gene])
}
saved <- fread('analyses/discovery_summary/training_audit/provisional_counts.tsv')[folder=='replication_Jan13']
for(path in names(paths))for(status in 0:1){
  rr <- saved[pathway==path & S==status]; z <- tb[yt==status,path]
  stopifnot(nrow(rr)==1,length(z)==rr$n,sum(z>0)==rr$carriers,sum(z)==rr$burden_sum)
}

dp <- fread('pheno1033_prs.saige.tca.ped');setorder(dp,Sample_ID)
ar <- fread('all1033wgs.prs.csv'); ar <- ar[match(dp$Sample_ID,Sample_ID)]
stopifnot(identical(as.character(ar$Sample_ID),as.character(dp$Sample_ID)),all(ar$SL==dp$SL))
yd <- as.integer(dp$SL-1);nd <- length(yd)
strata <- ifelse(dp$Pheno=='0','Control',as.character(dp$Pheno));islong <- strata!='Short'
stopifnot(nd==1033,sum(yd)==540,sum(strata=='Long')==97,sum(strata=='Control')==493,!anyDuplicated(dp$Sample_ID),!length(intersect(ids,dp$Sample_ID)))
weights <- trained_weights()
sc <- c(RET='RET_prs.SLC',EDNRB='EDNRB_prs.SLC',TF='other_prs.SLC',NRG1='NRG1_prs.SLC')
db <- sapply(names(sc),function(p){s<-ar[[sc[p]]];z<-(s-min(s))*2/historical_scales[p];stopifnot(max(abs(z-round(z)))<1e-8);round(z)})
saved <- fread('analyses/discovery_summary/pathway_counts.tsv')
for(path in names(paths))for(gr in unique(strata)){
  rr<-saved[pathway==path & group==gr];z<-db[strata==gr,path]
  stopifnot(nrow(rr)==1,length(z)==rr$n,sum(z>0)==rr$carriers,sum(z)==rr$burden_sum)
}

dc <- fread('comvar.SLC.raw');stopifnot(!anyDuplicated(dc$IID),!anyNA(match(dp$Sample_ID,dc$IID)));dc <- dc[match(dp$Sample_ID,IID)]
six <- vc(tc);stopifnot(length(six)==6,all(six%in%names(dc)))
gt6 <- as.matrix(tc[,..six]);gd6 <- as.matrix(dc[,..six])
w <- fread('full.meta.10snps.txt');w<-w[match(sub('_.*','',six),MarkerName)]
stopifnot(!anyNA(w$MarkerName),all(toupper(w$Allele1)==sub('.*_','',six)))
beta6 <- s8_beta(six)
# Extract only the seventh SNP into a temporary directory; all source files
# are read-only. The C dosage must have negative beta.
tmp <- tempfile('hscr_transfer_');dir.create(tmp)
exe <- Sys.which('plink');if(!nzchar(exe))exe<-'/opt/homebrew/bin/plink'
prefix <- file.path(tmp,'rs6532569')
log <- system2(exe,c('--bfile','meta/hscr.control.merge','--snp','4:96509169:C:T','--recode','A','--out',prefix),stdout=TRUE,stderr=TRUE)
if(!is.null(attr(log,'status'))&&attr(log,'status')!=0)stop(paste(log,collapse='\n'))
s7 <- fread(paste0(prefix,'.raw'));c7<-vc(s7);stopifnot(length(c7)==1,endsWith(c7,'_C'))
tg7 <- s7[[c7]][match(ids,s7$IID)];stopifnot(!anyNA(match(ids,s7$IID)))
d7 <- fread('common.var.new/4_96509169/rs6532569.raw');stopifnot(!anyDuplicated(d7$IID),!anyNA(match(dp$Sample_ID,d7$IID)));d7<-d7[match(dp$Sample_ID,IID)]
d7c<-vc(d7);stopifnot(length(d7c)==1,endsWith(d7c,'_C'),!anyNA(d7[[d7c]]))
gt7 <- cbind(gt6,'4:96509169_C'=tg7);gd7<-cbind(gd6,'4:96509169_C'=d7[[d7c]])
specs <- list(common6=list(gt=gt6,gd=gd6,beta=beta6),common7=list(gt=gt7,gd=gd7,beta=c(beta6,-.2909)))
unlink(tmp,recursive=TRUE)
policies <- c('no_PC','training_PC_adjusted_genetic_component')
mods <- c('common','pooled','pathways')

make_features <- function(spec,freq,policy){
  gt<-spec$gt; gd<-spec$gd
  den<-colSums(!is.na(gt)*freq);stopifnot(all(den>0))
  p<-colSums(gt*freq,na.rm=TRUE)/(2*den)
  for(j in seq_len(ncol(gt))){gt[is.na(gt[,j]),j]<-2*p[j];gd[is.na(gd[,j]),j]<-2*p[j]}
  common<-c(drop(sweep(gt,2,2*p,'-')%*%spec$beta/2),drop(sweep(gd,2,2*p,'-')%*%spec$beta/2))
  bb<-rbind(tb,db);bm<-colSums(tb*freq)/sum(freq)
  rare<-sweep(sweep(bb,2,bm,'-'),2,weights/2,'*')
  base<-cbind('(Intercept)'=1,common=common)
  if(policy!='no_PC'){
    pc<-as.matrix(tp[,.(PC1,PC2)]);pcmean<-colSums(pc*freq)/sum(freq)
    # Discovery genetic-component evaluation holds the unavailable transferable
    # PC terms at training means; discovery's unrelated PC axes are never used.
    pc<-rbind(pc,matrix(rep(pcmean,each=nd),nd,2,dimnames=list(NULL,c('PC1','PC2'))))
    base<-cbind(base,pc)
  }
  list(common=base,pooled=cbind(base,pooled_burden=rowSums(bb)),pathways=cbind(base,rare))
}

fit_one <- function(X,freq,firth=FALSE){
  ii<-which(freq>0);ww<-freq[ii];xx<-X[ii,,drop=FALSE]
  mu<-colSums(xx*ww)/sum(ww);mu[1]<-0
  sd<-sqrt(colSums(sweep(xx,2,mu,'-')^2*ww)/sum(ww));sd[1]<-1
  keep<-which(sd>1e-12);xs<-sweep(sweep(xx[,keep,drop=FALSE],2,mu[keep],'-'),2,sd[keep],'/')
  qq<-qr(xs*sqrt(ww),tol=1e-9);active<-sort(qq$pivot[seq_len(qq$rank)])
  keep<-keep[active];xs<-xs[,active,drop=FALSE]
  xt<-sweep(sweep(X[,keep,drop=FALSE],2,mu[keep],'-'),2,sd[keep],'/')
  warns<-character()
  fit<-withCallingHandlers(glm.fit(xs,yt[ii],weights=ww,family=binomial(),control=glm.control(maxit=100,epsilon=1e-9)),warning=function(e){warns<<-c(warns,conditionMessage(e));invokeRestart('muffleWarning')})
  cs<-fit$coefficients;se<-tryCatch(sqrt(diag(chol2inv(qr.R(fit$qr)))),error=function(e)rep(Inf,length(cs)))
  unstable<-!isTRUE(fit$converged)||any(!is.finite(cs))||any(!is.finite(se))||max(abs(cs))>20||max(se)>10||any(grepl('did not converge|numerically 0 or 1',warns))
  if(firth){
    softplus<-function(x)pmax(x,0)+log1p(exp(-abs(x)))
    obj<-function(b,grad=FALSE){
      eta<-drop(xs%*%b);pp<-plogis(eta);vw<-pmax(pp*(1-pp),1e-14)*ww
      ch<-tryCatch(chol(crossprod(xs,xs*vw)),error=function(e)NULL)
      if(is.null(ch))return(if(grad)rep(1e8,length(b))else 1e20)
      if(!grad)return(-sum(ww*(yt[ii]*eta-softplus(eta)))-sum(log(diag(ch))))
      h<-rowSums((xs%*%chol2inv(ch))*xs)*vw
      -drop(crossprod(xs,ww*(yt[ii]-pp)+h*(.5-pp)))
    }
    start<-if(all(is.finite(cs)))pmax(pmin(cs,5),-5)else rep(0,ncol(xs))
    op<-optim(start,obj,function(b)obj(b,TRUE),method='BFGS',control=list(maxit=400,reltol=1e-10))
    if(op$convergence!=0)stop('Firth optimization failed')
    cs<-op$par;eta<-drop(xs%*%cs)
    delta<-uniroot(function(z)sum(ww*(plogis(eta+z)-yt[ii])),c(-50,50),tol=1e-10)$root;cs[1]<-cs[1]+delta
  }
  pred<-plogis(drop(xt%*%cs));stopifnot(all(is.finite(pred)))
  co<-setNames(rep(0,ncol(X)),colnames(X));co[keep]<-cs/sd[keep]
  co[1]<-co[1]-sum(mu[keep[-1]]*co[keep[-1]])
  stopifnot(max(abs(plogis(drop(X%*%co))-pred))<1e-8)
  list(pred=pred,coef=co,firth=firth,unstable=unstable,removed=ncol(X)-length(keep),warnings=length(warns))
}
fit_group <- function(fe,tf){
  z<-lapply(fe,fit_one,freq=tf)
  if(any(vapply(z,`[[`,logical(1),'unstable')))z<-lapply(fe,fit_one,freq=tf,firth=TRUE)
  z
}
metrics <- function(pred,idx,freq){
  ii<-rep(idx,times=freq[idx]);yy<-yd[ii];pp<-pred[ii]
  c(AUROC=as.numeric(pROC::auc(pROC::roc(yy,pp,levels=c(0,1),direction='<',quiet=TRUE))),AUPRC=PRROC::pr.curve(scores.class0=pp[yy==1],scores.class1=pp[yy==0])$auc.integral)
}
run <- function(tf=rep(1L,nt),df=rep(1L,nd),save=FALSE){
  rows<-coefs<-preds<-list();diag<-c(fits=0L,firth_fits=0L,removed_terms=0L,warnings=0L)
  for(sp in names(specs))for(policy in policies){
    fe<-make_features(specs[[sp]],tf,policy);z<-fit_group(fe,tf)
    for(mod in mods){
      zz<-z[[mod]];pp<-zz$pred[nt+seq_len(nd)]
      diag<-diag+c(fits=1L,firth_fits=as.integer(zz$firth),removed_terms=zz$removed,warnings=zz$warnings)
      for(pop in c('all_discovery','Long_global')){
        ii<-if(pop=='all_discovery')seq_len(nd)else which(islong);mt<-metrics(pp,ii,df)
        rows[[length(rows)+1]]<-data.table(common_set=sp,PC_policy=policy,model=mod,population=pop,n=sum(df[ii]),cases=sum(df[ii]*yd[ii]),AUROC=mt[1],AUPRC=mt[2])
      }
      if(save){
        coefs[[length(coefs)+1]]<-data.table(common_set=sp,PC_policy=policy,model=mod,term=names(zz$coef),coefficient=unname(zz$coef))
        preds[[paste(sp,policy,mod,sep=':')]]<-pp
      }
    }
  }
  list(metrics=rbindlist(rows),coefficients=if(save)rbindlist(coefs)else NULL,predictions=preds,diagnostics=diag)
}

point<-run(save=TRUE);cat('POINT ESTIMATES\n');print(point$metrics);print(point$diagnostics);flush.console()
boots<-vector('list',B);started<-proc.time()[3]
for(bb in seq_len(B)){
  set.seed(seed+bb*733L)
  ti<-unlist(lapply(0:1,function(status){ii<-which(yt==status);sample(ii,length(ii),replace=TRUE)}))
  di<-unlist(lapply(unique(strata),function(gr){ii<-which(strata==gr);sample(ii,length(ii),replace=TRUE)}))
  boots[[bb]]<-tryCatch(run(tabulate(ti,nt),tabulate(di,nd)),error=function(e)list(error=conditionMessage(e)))
  if(bb%%100==0){cat('BOOTSTRAP',bb,'/',B,'elapsed',round(proc.time()[3]-started,1),'seconds\n');flush.console()}
}
bad<-which(vapply(boots,function(x)!is.null(x$error),logical(1)));stopifnot(length(bad)==0)
key<-c('common_set','PC_policy','model','population')
perf<-copy(point$metrics);drows<-list()
comparisons<-list(c('pathways','common'),c('pooled','common'),c('pathways','pooled'))
for(i in seq_len(nrow(perf)))for(met in c('AUROC','AUPRC')){
  vals<-vapply(boots,function(z)z$metrics[[met]][i],numeric(1));qs<-if(B)quantile(vals,c(.025,.975))else c(NA_real_,NA_real_);v<-perf[[met]][i]
  for(k in c('basic_lower','basic_upper','percentile_lower','percentile_upper','bootstrap_bias'))if(!paste(met,k,sep='_')%in%names(perf))perf[,(paste(met,k,sep='_')):=NA_real_]
  perf[i,(paste(met,c('basic_lower','basic_upper','percentile_lower','percentile_upper','bootstrap_bias'),sep='_')):=list(max(0,2*v-qs[2]),min(1,2*v-qs[1]),qs[1],qs[2],if(B)mean(vals)-v else NA_real_)]
}
for(sp in names(specs))for(policy in policies)for(pop in c('all_discovery','Long_global'))for(cp in comparisons){
  ia<-which(perf$common_set==sp & perf$PC_policy==policy & perf$population==pop & perf$model==cp[1]);ib<-which(perf$common_set==sp & perf$PC_policy==policy & perf$population==pop & perf$model==cp[2]);stopifnot(length(ia)==1,length(ib)==1)
  rr<-data.table(common_set=sp,PC_policy=policy,population=pop,comparison=paste(cp,collapse=' minus '))
  for(met in c('AUROC','AUPRC')){
    v<-perf[[met]][ia]-perf[[met]][ib];vals<-vapply(boots,function(z)z$metrics[[met]][ia]-z$metrics[[met]][ib],numeric(1));qs<-if(B)quantile(vals,c(.025,.975))else c(NA_real_,NA_real_)
    rr[,(paste(met,c('delta','basic_lower','basic_upper','percentile_lower','percentile_upper','bootstrap_bias'),sep='_')):=list(v,max(-1,2*v-qs[2]),min(1,2*v-qs[1]),qs[1],qs[2],if(B)mean(vals)-v else NA_real_)]
  };drows[[length(drows)+1]]<-rr
}
delta<-rbindlist(drows)
perf[,bootstrap_n:=B];delta[,bootstrap_n:=B]
fwrite(perf,file.path(out,'model_performance.tsv'),sep='\t');fwrite(delta,file.path(out,'model_differences.tsv'),sep='\t')
fwrite(point$coefficients,file.path(out,'training_coefficients.tsv'),sep='\t')
allinputs<-c('weights/S8_combined_weights.tsv','scripts/scoring.R','weights/Table1_training_results.tsv','replication/rep.pheno.txt','replication/comvar10snps.raw',unname(files),'full.meta.10snps.txt','all1033wgs.prs.csv','pheno1033_prs.saige.tca.ped','comvar.SLC.raw','common.var.new/4_96509169/rs6532569.raw','meta/hscr.control.merge.bed','meta/hscr.control.merge.bim','meta/hscr.control.merge.fam','analyses/training_transfer/run_transfer.R')
preprocessing<-list(common=lapply(specs,function(s){p<-colSums(s$gt,na.rm=TRUE)/(2*colSums(!is.na(s$gt)));data.table(variant=colnames(s$gt),beta=s$beta,training_AF=p,imputed_dosage=2*p,center_dosage=2*p)}),rare_burden_centers=colMeans(tb),training_PC_centers=colMeans(as.matrix(tp[,.(PC1,PC2)])))
checks<-list(training_n=nt,training_cases=sum(yt),training_controls=sum(yt==0),training_missing_common6=sum(is.na(gt6)),training_missing_rs6532569=sum(is.na(tg7)),discovery_missing_common6=sum(is.na(gd6)),training_counts=tb,training_manifest=rbindlist(manifest),common6=six,weights=weights,point_diagnostics=point$diagnostics,bootstrap_diagnostics=if(B)Reduce(`+`,lapply(boots,`[[`,'diagnostics'))else NULL)
saveRDS(list(point=point,bootstrap=lapply(boots,function(x)list(metrics=x$metrics,diagnostics=x$diagnostics)),checks=checks,preprocessing=preprocessing,training_ids=ids,discovery_ids=dp$Sample_ID,seed=seed,session=sessionInfo(),input_hashes=tools::md5sum(allinputs)),file.path(out,'analysis_state.rds'))
