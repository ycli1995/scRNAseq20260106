#! /Bio/User/songlianhao/conda/bin/Rscript
library(TrustVDJ)

vdj = readRDS('vdj.rds')
clono = readLines('clono.xls')
writeLines(unlist(lapply(clono, function(c) {
  i = which(vdj@groups$KD@consensus@ClonoID == c)
  unique(grep('TRB', paste0(
    vdj@groups$KD@consensus@Vgene[i], '~', vdj@groups$KD@consensus@Jgene[i]), value = T))[1]
})), 'vjB.xls')
