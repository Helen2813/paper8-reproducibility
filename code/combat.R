
a=commandArgs(trailingOnly=TRUE)
dat=read.delim(a[1],check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="",na.strings=character())
symbols=as.character(dat[[1]])
x=as.matrix(dat[,-1,drop=FALSE]);storage.mode(x)="double"
meta=read.delim(a[2],stringsAsFactors=FALSE,na.strings=character())
keep=match(meta$gsm,colnames(x))
stopifnot(!anyNA(keep),length(unique(keep))==nrow(meta),nrow(x)==44341)
x=x[,keep,drop=FALSE];rownames(x)=symbols
stopifnot(all(is.finite(x)))
mod=NULL
if(a[4]=="OUTCOME"){
 condition=ifelse(meta$truth==1,"endometriosis","healthy")
 mod=model.matrix(~condition)
}
z=sva::ComBat(dat=x,batch=meta$batch,mod=mod,ref.batch=if(a[5]=='none') NULL else as.integer(a[5]),par.prior=TRUE,prior.plots=FALSE)
if(a[5]!='none'){
 ii=which(meta$batch==as.integer(a[5]))
 stopifnot(length(ii)>0,max(abs(x[,ii]-z[,ii]))<1e-10)
}
panel=readLines(a[3],warn=FALSE)
idx=which(symbols %in% panel)
# Within the test batch, subtract within-design means. The residual slope
# is the empirical multiplicative correction on that row, including any
# unadjusted constant rows for which the slope may be undefined.
te=which(meta$batch==2)
stopifnot(length(te)==37)
u=x[idx,te,drop=FALSE]
v=z[idx,te,drop=FALSE]
gr=if(a[4]=="OUTCOME") meta$truth[te] else rep(1,length(te))
for(k in unique(gr)){
 jj=which(gr==k)
 u[,jj]=u[,jj,drop=FALSE]-rowMeans(u[,jj,drop=FALSE])
 v[,jj]=v[,jj,drop=FALSE]-rowMeans(v[,jj,drop=FALSE])
}
den=rowSums(u*u)
slope=ifelse(den>1e-16,rowSums(u*v)/den,NA_real_)
err=apply(abs(v-u*slope),1,max)
write.table(data.frame(row=idx,symbol=symbols[idx],multiplier=slope,delta_equiv=1/slope^2,maxerr=err),a[7],sep="\t",quote=FALSE,row.names=FALSE)
f=factor(symbols[idx],levels=panel)
tot=rowsum(z[idx,,drop=FALSE],group=f,reorder=TRUE)[panel,,drop=FALSE]
avg=sweep(tot,1,tabulate(as.integer(f),nbins=270),"/")
stopifnot(nrow(avg)==270,ncol(avg)==nrow(meta),all(is.finite(avg)))
writeBin(as.double(avg),a[6],size=8,endian="little")
