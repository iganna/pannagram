import json
import tskit
ts=tskit.load("lyrata.trees")
v=iter(ts.variants())
train=set(int(r.split()[0]) for r in open("train.tsv"))
names=[json.loads(ts.individual(ts.node(u).individual).metadata)["name"] for u in ts.samples()]
for row in open("singer.vcf"):
    if row.startswith("##"):continue
    if row.startswith("#"):
        assert row.split()[9:]==names
        continue
    cols=row.split()
    p=int(cols[1])
    if p not in train:continue
    var=next(v)
    assert var.site.position==p-1
    assert [var.alleles[i] for i in var.genotypes]==[cols[3+int(x)] for x in cols[9:]]
    train.remove(p)
assert not train and next(v,None) is None
print("Verified",ts.num_sites,"sites and",len(names),"samples")
