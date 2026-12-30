suppressPackageStartupMessages({library(affy);library(hgu133plus2cdf)})
x=c('GSM109814','GSM150197','GSM1256653','GSM742055')
jobs=lapply(x,function(g){
 z=exprs(affy::mas5(ReadAffy(filenames=paste0('cel/',g,'.CEL')),sc=500))
 stopifnot(nrow(z)==54675,ncol(z)==1,all(is.finite(z)))
 write.table(data.frame(probe=rownames(z),value=z[,1]),paste0("reference/",g,".tsv"),quote=FALSE,sep="\t",row.names=FALSE);g
})
stopifnot(identical(unname(unlist(jobs)),x))
