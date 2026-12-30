
a=commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(affy))
obj=ReadAffy(celfile.path=a[1])
r=exprs(rma(obj))
stopifnot(nrow(r)==54675,all(is.finite(r)))
write.table(data.frame(probe=rownames(r),r,check.names=FALSE),a[2],sep="\t",quote=FALSE,row.names=FALSE)
