library(pannagram)
f="../../pan.h5"
ids=h5AccNames(f)
starts=c(901264,922105,901479)-10
ends=c(901309,922215,901536)+10
out=file("msa.tsv","w")
for(id in ids){
 seq=toupper(paste(readLines(paste0("../../../lyrata/pannagram_n/.intermediate/chromosomes/",id,"_chr6.fasta"))[-1],collapse=""))
 x=h5IvlRead(f,id)
 for(i in 1:3){
  pos=starts[i]:ends[i]
  chars=rep("-",length(pos))
  for(j in which(x$pan.beg<=ends[i] & x$pan.beg+x$len>starts[i])){
   k=which(pos>=x$pan.beg[j] & pos<x$pan.beg[j]+x$len[j])
   p=x$acc.beg[j]+x$delta[j]*(pos[k]-x$pan.beg[j])
   chars[k]=substring(seq,p,p)
   if(x$delta[j]<0) chars[k]=chartr("ACGTRYMKSWBDHVN","TGCAYRKMSWVHDBN",chars[k])
  }
  cat(id,i,starts[i],paste(chars,collapse=""),sep="\t",file=out)
  cat("\n",file=out)
 }
}
close(out)
