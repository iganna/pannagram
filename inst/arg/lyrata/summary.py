import gzip,csv,collections
def rows(kind):
    with gzip.open(kind+"_scores.tsv.gz","rt") as f:
        yield from csv.DictReader(f,delimiter="\t")
s=collections.Counter()
for r in rows("snp"):
    x=int(r["excess"])
    assert x>=0
    s[r["kind"],x==0]+=1
p=collections.Counter()
for r in rows("pav"):
    c=r["compatible"]
    assert c!="NA"
    n=int(r["n_present"])
    x,y=int(r["left_excess"]),int(r["right_excess"])
    assert min(x,y)>=0
    p["all",c]+=1
    if 1<n<29:
        p["informative",c]+=1
        if max(int(r["left_dist"]),int(r["right_dist"]))<=1000:p["within1000",c]+=1
        p["left_fit",int(x==0)]+=1
        p["right_fit",int(y==0)]+=1
with open("summary.tsv","w") as out:
    print("group","total","compatible","percent",sep="\t",file=out)
    for data in [s,p]:
        for group in sorted(set(k[0] for k in data)):
            n=sum(v for (k,c),v in data.items() if k==group)
            yes=sum(v for (k,c),v in data.items() if k==group and int(c)==1)
            print(group,n,yes,round(100*yes/n,3),sep="\t",file=out)
print(sum(s.values()),p)
