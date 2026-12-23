import json
import tskit, bisect, gzip, collections, functools
ts=tskit.load("lyrata.trees")
names=[json.loads(ts.individual(ts.node(u).individual).metadata)["name"] for u in ts.samples()]
assert len(names)==30
markers=[int(x.split()[0])-1 for x in open("train.tsv")]
assert markers==list(ts.sites_position)
print("trees",ts.num_trees,"sites",ts.num_sites,"samples",ts.num_samples,flush=True)
stats=collections.Counter()
def steps(tree,g,k):
    if tree.num_roots!=1: return -1
    return len(tree.map_mutations(g,list("ACGT")[:k])[1])-k+1

def topology(tree):
    if tree.num_roots!=1: return None
    return frozenset(sum(1<<int(i) for i in tree.samples(u)) for u in tree.nodes() if 1<tree.num_samples(u)<30)
def compatible(x,y):
    if x is None or y is None:return "NA"
    return int(all((a&b) in (0,a,b) for a in x-y for b in y-x))
def pav():
    a,b=ts.first(),ts.first()
    prev=None
    with open("pav.tsv") as f,gzip.open("pav_scores.tsv.gz","wt",compresslevel=2) as out:
        next(f)
        print("start end n_present left_dist right_dist compatible left_excess right_excess".replace(" ","\t"),file=out)
        for line in f:
            s,e,m=map(int,line.split())
            j=bisect.bisect_left(markers,s)
            assert j==len(markers) or markers[j]>=e
            if j==0 or j==len(markers):
                stats["edge"]+=1
                continue
            l,r=markers[j-1:j+1]
            if j!=prev:
                while a.interval.right<=l:a.next()
                while b.interval.right<=r:b.next()
                c=compatible(topology(a),topology(b))
                prev=j
            g=[(m>>i)&1 for i in range(30)]
            x,y=steps(a,g,2),steps(b,g,2)
            n=sum(g)
            stats["pav",c,"informative" if 1<n<29 else "singleton",x==0,y==0]+=1
            print(s,e,n,s-l,r-e+1,c,x,y,sep="\t",file=out)
def snps():
    tree=ts.first()
    train=set(markers)
    with gzip.open("snp_scores.tsv.gz","wt",compresslevel=2) as out:
        print("pos1\tkind\tcalled\talleles\texcess",file=out)
        for line in open("snps.vcf"):
            if line.startswith("##"):continue
            if line.startswith("#"):
                assert names==line.split()[9:]
                continue
            row=line.split()
            p=int(row[1])-1
            if p in train:
                train.remove(p)
                continue
            if not markers[0]<=p<=markers[-1]:
                stats["edge_snp"]+=1
                continue
            while tree.interval.right<=p:tree.next()
            g=[-1 if x=="./." else int(x[0]) for x in row[9:]]
            n=30-g.count(-1)
            k=len(set(g)-{-1})
            assert max(g)==k-1 and k>=2
            kind=("partial" if n<30 else "full")+("_multi" if k>2 else "_single" if min(g.count(0),g.count(1))==1 else "_biallelic")
            x=steps(tree,g,k)
            stats[kind,x==0]+=1
            print(p+1,kind,n,k,x,sep="\t",file=out)
        assert not train
if __name__=="__main__":
    import sys
    (pav if sys.argv[1]=="pav" else snps)()
    print(stats)
