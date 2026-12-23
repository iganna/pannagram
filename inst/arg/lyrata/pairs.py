import gzip,collections
pairs={}
with gzip.open("pav_scores.tsv.gz","rt") as f:
    next(f)
    for line in f:
        s,e,n,l,r,c,x,y=map(int,line.split())
        key=(s-l+1,e+r)
        rec=pairs.setdefault(key,[c,0,0,0])
        assert rec[0]==c
        rec[1]+=1
        rec[2]+=int(1<n<29)
        rec[3]+=e-s
counts=collections.Counter()
with open("pairs.tsv","w") as out:
    print("left_pos1 right_pos1 compatible intervals informative pav_columns".replace(" ","\t"),file=out)
    for (a,b),vals in pairs.items():
        print(a,b,*vals,sep="\t",file=out)
        counts["all",vals[0]]+=1
        if vals[2]:counts["informative",vals[0]]+=1
        if b-a<=1000:counts["short",vals[0]]+=1
print(counts)
