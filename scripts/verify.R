# Run from repository root after all analyses and paired tests finish.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
s <- fread('weights/S8_combined_weights.tsv')
stopifnot(nrow(s)==11L,identical(s$beta,c(1.4506,1.4295,.5051,.4553,1.9151,.3818,.2909,.65,1.4077,.534,.8248)),
  identical(s$effect_allele,c('C','C','G','T','A','G','T','C','T','A','T')))
t1 <- fread('weights/Table1_training_results.tsv')
near <- function(x,y,tol=1e-9)stopifnot(length(x)==length(y),all(is.finite(x)),max(abs(x-y))<tol)
near(exp(t1$beta),t1$OR)
near(exp(t1$beta_lower),t1$OR_lower);near(exp(t1$beta_upper),t1$OR_upper)
near(t1$p_wald_bonferroni,p.adjust(t1$p_wald,'bonferroni'))
stopifnot(all(t1$separation=='none'),all(t1$case_n==150),all(t1$control_n==288))
# Independently reconstruct score distributions with allele-aware weighted sums.
g <- merge(fread('comvar.SLC.raw'),fread('common.var.new/4_96509169/rs6532569.raw'),by='IID')
b <- fread('analyses/gene_ablation/gene_burdens.tsv')[match(g$IID,Sample_ID)]
stopifnot(nrow(b)==1033,all(b$Sample_ID==g$IID),!anyDuplicated(g$IID))
cc <- numeric(nrow(b))
for(i in 1:nrow(s)){
  nm <- grep(paste0('^',s$MarkerName[i],'_'),names(g),value=TRUE)
  stopifnot(length(nm)==1,sub('.*_','',nm) %in% c(s$effect_allele[i],s$other_allele[i]))
  dose <- g[[nm]];p <- sum(dose,na.rm=TRUE)/(2*length(dose));dose[is.na(dose)] <- p
  cc <- cc+(dose-2*p)*s$beta[i]*(if(endsWith(nm,s$effect_allele[i]))1 else -1)/2
}
bb <- as.matrix(b[,paste0('pathway_',t1$pathway),with=FALSE])
rare <- drop(sweep(bb,2,colMeans(bb),'-') %*% t1$beta/2)
a <- fread('analyses/discovery_summary/Figure2A_subtype_tests.tsv')
for(i in 1:nrow(a)){
  z<-if(a$score[i]=='common')cc else rare
  x<-z[b$group==a$group1[i]];y<-z[b$group==a$group2[i]]
  near(mean(x),a$mean1[i]);near(mean(y),a$mean2[i])
  near(log(wilcox.test(x,y,exact=FALSE,correct=TRUE)$p.value),log(a$p[i]),1e-7)
}
c10<-fread('analyses/stratification/group_counts.tsv')
e10<-fread('analyses/stratification/effect_estimates.tsv')
for(i in 1:nrow(e10)){
  e<-e10[i];q<-c10[population==e$population & score==e$score]
  r<-q[group==if(e$score=='Common PRS')'Q2' else 'Noncarrier']; v<-q[group==e$group]
  near((v$cases/v$controls)/(r$cases/r$controls),e$OR,1e-7)
}
families <- list(
 c('analyses/primary_cv','P_bootstrap_Holm_all18',18,1000),
 c('analyses/primary_cv/ridge_four_pathways','P_Holm_all12',12,1000),
 c('analyses/gene_ablation','P_Holm_Item5_32',32,1000),
 c('analyses/variant_masks','P_Holm_Item6_16',16,1000),
 c('analyses/variant_masks/cadd25_extension','P_Holm_Item6_24',24,1000),
 c('analyses/clinical_sensitivity','P_Holm_Item7_20',20,1000),
 c('analyses/clinical_sensitivity/sex_adjusted_global','P_Holm_Item7_global_sex_32',32,4999))
for(spec in families){
  dir<-spec[1];n<-as.integer(spec[3]);B<-as.integer(spec[4])
  perf<-fread(file.path(dir,'performance_summary.tsv')); delta<-fread(file.path(dir,'paired_model_differences.tsv'))
  stopifnot(all(perf$bootstrap_success==B),all(delta$bootstrap_success==B),
            all(perf$CV>=0 & perf$CV<=1))
  adjusted<-delta[[spec[2]]];ok<-!is.na(adjusted);stopifnot(sum(ok)==n)
  near(adjusted[ok],p.adjust(delta$P_bootstrap_centered_2s[ok],'holm'))
  state<-readRDS(file.path(dir,'analysis_state.rds'))
  stopifnot(length(state$bootstrap)==B,all(vapply(state$bootstrap,function(z)is.null(z$error),logical(1))),
      setequal(seq_len(B),vapply(state$bootstrap,function(z)z$id,integer(1))))
  cat(dir,':',B,'successful resamples;',n,'adjusted paired tests\n')
}
d<-fread('analyses/primary_cv/paired_model_differences.tsv')
p<-fread('analyses/primary_cv/performance_summary.tsv')
for(i in 1:nrow(d)){
  r<-d[i];m<-strsplit(r$comparison,' minus ',fixed=TRUE)[[1]]
  sub<-p[population==r$population & metric==r$metric]
  near(sub[model==m[1],CV]-sub[model==m[2],CV],r$delta)
}
tr<-fread('analyses/training_transfer/model_differences.tsv')
stopifnot(nrow(tr)==24,all(tr$bootstrap_n==1000))
near(c(tr$AUROC_P_bootstrap_Holm_all48,tr$AUPRC_P_bootstrap_Holm_all48),
     p.adjust(c(tr$AUROC_P_bootstrap_centered_2s,tr$AUPRC_P_bootstrap_centered_2s),'holm'))
cat('Training, Fig. 2A/2D, primary contrasts, transfer and multiplicity checks passed.\n')
