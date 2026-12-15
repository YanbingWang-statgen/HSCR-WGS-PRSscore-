# Convert published effect alleles to the allele counted by PLINK.
s8_beta <- function(columns){
  s <- data.table::fread('weights/S8_combined_weights.tsv')
  rows <- s[match(sub('_.*','',columns),MarkerName)]
  counted <- sub('.*_','',columns)
  stopifnot(!anyNA(rows$beta),!anyDuplicated(rows$MarkerName),
            all(counted==rows$effect_allele | counted==rows$other_allele))
  ifelse(counted==rows$effect_allele,rows$beta,-rows$beta)
}
trained_weights <- function(){
  a <- data.table::fread('weights/Table1_training_results.tsv')
  stopifnot(identical(a$pathway,c('RET','EDNRB','TF','NRG1')))
  setNames(a$beta,a$pathway)
}
historical_scales <- c(RET=.6689,EDNRB=.7112,TF=2.2581,NRG1=.4316)
