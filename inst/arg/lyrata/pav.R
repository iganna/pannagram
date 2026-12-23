library(pannagram)
r=read.delim("rank.tsv")[1,]
f="pan.h5"
ids=h5AccNames(f)
stopifnot(identical(ids,strsplit(readLines("singer.vcf",n=3)[3],"\t")[[1]][-(1:9)]))
n=r$columns
v=numeric(n+1)
for(i in seq_along(ids)){
 x=h5IvlRead(f,ids[i])
 a=x$pan.beg;b=a+x$len
 v[a]=v[a]+2^(i-1)
 v[b]=v[b]-2^(i-1)
}
m=rle(as.integer(cumsum(v)[1:n]))
end=cumsum(m$lengths)
d=data.frame(start=end-m$lengths,end=end,mask=m$values)
d=subset(d,mask>0 & mask<2^30-1)
stopifnot(sum(d$end-d$start)==r$pav)
write.table(d,"pav.tsv",sep="\t",quote=F,row.names=F)
