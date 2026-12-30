# Run inside this folder. Pass path to the directory of the 3 GEO series_matrix.txt.gz files.
args=commandArgs(TRUE);stopifnot(length(args)==1)
library(randomForest);library(limma);library(sva)
options(digits=15)
wr=function(d,path)write.table(d,path,sep="\t",row.names=FALSE,quote=FALSE)
read_geo=function(s){
 file=file.path(args[1],paste0(s,"_series_matrix.txt.gz"))
 con=gzfile(file,"rt");on.exit(close(con))
 repeat{line=readLines(con,n=1,warn=FALSE);stopifnot(length(line)==1)
 if(startsWith(line,"!series_matrix_table_begin")) break}
 a=read.delim(con,comment.char="!",check.names=FALSE,na.strings=c("null","NA","N/A",""),row.names=1)
 x=as.matrix(a[!startsWith(rownames(a),"AFFX"),,drop=FALSE])
 stopifnot(is.numeric(x),!anyDuplicated(colnames(x)),!anyDuplicated(rownames(x)))
 if(s=="GSE6364"){stopifnot(min(x,na.rm=TRUE)>0,max(x,na.rm=TRUE)>1000);x=log2(x)}
 else stopifnot(max(x,na.rm=TRUE)<30)
 x
}
tr=read.delim("train.tsv");pn=read.delim("panel.tsv");probes=strsplit(pn$shared_probe_ids,";",fixed=TRUE)
p=unlist(probes);symbols=rep(pn$gene,lengths(probes))
A=read_geo("GSE25628");B=read_geo("GSE6364");V=read_geo("GSE51981")
shared=sort(Reduce(intersect,list(rownames(A),rownames(B),rownames(V))),method="radix")
X=cbind(A[shared,],B[shared,]);stopifnot(length(shared)==22215,all(p%in%shared),all(is.finite(X)),all(is.finite(V[p,])),identical(colnames(X),tr$gsm),ncol(V)==148,sum(tr$label)==37)
features=function(xx)t(limma::avereps(xx[p,,drop=FALSE],ID=symbols)[pn$gene,,drop=FALSE])
test=features(V)
external=read.delim("external.tsv")
stopifnot(ncol(test)==5,nrow(test)==148,!anyDuplicated(external$gsm),
          nrow(external)==148,setequal(rownames(test),external$gsm),
          !anyDuplicated(tr$gsm),!anyDuplicated(pn$gene))
wr(data.frame(gsm=rownames(test),test),"external_five.tsv")
meta2=read.delim('provenance.tsv')
tissue=meta2$tissue[match(tr$gsm,meta2$gsm)]
stopifnot(sum(tissue=='ectopic')==8,sum(tissue=='eutopic')==8,sum(tissue=='normal')==6,
          all(tr$label[tissue%in%c('eutopic','ectopic')]==1),all(tr$label[tissue=='normal']==0))
seeds=c(1234567,112358,314159,271828,161803)
out=list();designs=list();tinputs=list()
for(k in c("full","drop_exact","drop_possible","drop_internal"))for(omit in c("none","ectopic","eutopic")){
 if(k %in% c("drop_possible","drop_internal") && omit!="none") next
 keep=(k=='full'|tr$drop26==0)&(tissue!=omit)
 if(k %in% c("drop_possible","drop_internal")) keep=keep & tr$possible_cross==0
 if(k=="drop_internal") keep=keep & tr$possible_internal==0
 meta=tr[keep,];P=X[,keep,drop=FALSE];b=factor(meta$series)
 y=factor(ifelse(meta$label==1,"ENDO","CONTROL"),levels=c("CONTROL","ENDO"))
 stopifnot(identical(colnames(P),meta$gsm),sum(keep)==c(full=59,drop_exact=33,drop_possible=32,drop_internal=30)[k]-8*(omit!="none"),
 sum(meta$label)==(if(k=="full")37 else 18)-8*(omit!="none"))
 # Every removal occurs before the batch fit. No external values or outcome covariates.
 Z=sva::ComBat(dat=P,batch=b,mod=NULL,par.prior=TRUE,prior.plots=FALSE)
 U=features(Z)
 stopifnot(all(is.finite(U)),identical(colnames(U),colnames(test)),identical(rownames(U),meta$gsm))
 designs[[length(designs)+1]]=data.frame(split=k,omit=omit,n=nrow(meta),cases=sum(meta$label),controls=sum(!meta$label),GSE25628=sum(meta$series=="GSE25628"),GSE6364=sum(meta$series=="GSE6364"))
 tinputs[[length(tinputs)+1]]=data.frame(split=k,omit=omit,gsm=rownames(U),U)
 for(seed in seeds){
  set.seed(seed)
  m=randomForest::randomForest(x=U,y=y,ntree=1000,nPerm=50)
  score=predict(m,newdata=test,type="prob")[,"ENDO"]
  stopifnot(identical(names(score),rownames(test)),all(score>=0 & score<=1))
  out[[length(out)+1]]=data.frame(split=k,omit=omit,seed=seed,gsm=names(score),vote=as.numeric(score))
 }
}
s=do.call(rbind,out)
wr(s,'deposited_predictions.tsv')
wr(do.call(rbind,designs),'designs.tsv')
wr(do.call(rbind,tinputs),'deposited_features.tsv')
writeLines(capture.output(sessionInfo()),'deposited_R_session.txt')
