library(pannagram)
res=do.call(rbind,lapply(1:8,function(i){
 f=sprintf("../lyrata/pannagram_n/features/alignments/pan_%d_%d.h5",i,i)
 ids=h5AccNames(f)
 n=h5AccLen(f,ids[1])
 cov=integer(n+1)
 for(id in ids){
 x=h5IvlRead(f,id)
 a=x$pan.beg;b=a+x$len
 cov[a]=cov[a]+1L
 cov[b]=cov[b]-1L
 }
 k=cumsum(cov)[1:n]
 stopifnot(length(ids)==30,min(k)>=0,max(k)<=30)
 data.frame(chr=i,columns=n,empty=sum(k==0),core=sum(k==30),pav=sum(k>0 & k<30),fraction=sum(k>0 & k<30)/sum(k>0))
}))
write.table(res[order(res$fraction),],"rank.tsv",sep="\t",quote=F,row.names=F)
