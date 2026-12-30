# A single changed test label enters ComBat. The classifier stays frozen.
args=commandArgs(trailingOnly=TRUE)
dat=read.delim(args[1],check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="",na.strings=character())
sym=as.character(dat[[1]])
meta=read.delim(args[2],stringsAsFactors=FALSE)
stopifnot(nrow(dat)==44341,all(meta$gsm %in% colnames(dat)))
x=as.matrix(dat[,meta$gsm,drop=FALSE])
storage.mode(x)="double"
rownames(x)=sym
rm(dat)
genes=readLines(args[3])
ref=as.integer(args[4])
ii=which(meta$batch==2)
ix=which(sym %in% genes)
stopifnot(length(ix)==541,length(ii)==37,all(is.finite(x)),length(genes)==270)
groups=factor(sym[ix],levels=genes)
counts=tabulate(as.integer(groups),nbins=270)
stopifnot(min(counts)>0)
for(gsm in readLines(args[5])){
  j=match(gsm,meta$gsm)
  stopifnot(j %in% ii)
  y=meta$truth
  y[j]=1-y[j]
  condition=factor(ifelse(y==1,"endometriosis","healthy"),levels=c("endometriosis","healthy"))
  z=sva::ComBat(dat=x,batch=meta$batch,mod=model.matrix(~condition),ref.batch=ref,par.prior=TRUE,prior.plots=FALSE)
  stopifnot(all(is.finite(z)),max(abs(z[,meta$batch==ref]-x[,meta$batch==ref]))<1e-9)
  tot=rowsum(z[ix,ii,drop=FALSE],group=groups,reorder=TRUE)[genes,,drop=FALSE]
  avg=sweep(tot,1,counts,"/")
  stopifnot(identical(dim(avg),c(270L,37L)),all(is.finite(avg)))
  fn=paste0(gsm,".bin")
  writeBin(as.double(avg),paste0(fn,".tmp"),size=8,endian="little")
  stopifnot(file.rename(paste0(fn,".tmp"),fn))
  rm(z)
}
