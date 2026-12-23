import tsinfer, numpy as np, csv, collections
row=next(csv.DictReader(open("rank.tsv"),delimiter="\t"))
chrom=row["chr"]
counts=collections.Counter()
with open("singer.vcf") as f, open("train.tsv","w") as out, tsinfer.SampleData(sequence_length=int(row["columns"])) as data:
    last=-100
    for line in f:
        if line.startswith("##"): continue
        if line.startswith("#"):
            names=line.split()[9:]
            assert len(names)==30
            for name in names: data.add_individual(ploidy=1,metadata={"name":name})
            continue
        ch,pos,_,ref,alt,*rest=line.split()
        assert ch=="PanGen_Chr"+chrom and len(ref)==len(alt)==1 and ref!=alt and {ref,alt}<=set("ACGT")
        p=int(pos)-1
        g=list(map(int,rest[4:]))
        assert len(g)==30 and set(g)=={0,1}
        if min(sum(g),30-sum(g))<2: counts["singleton"]+=1; continue
        if p-last<100: counts["near"]+=1; continue
        data.add_site(p,g,alleles=[ref,alt],ancestral_allele=int(sum(g)>15))
        last=p
        counts["train"]+=1
        print(pos,ref,alt,sep="\t",file=out)
print(counts,flush=True)
ts=tsinfer.infer(data,num_threads=6)
ts.dump("lyrata.trees")
print(ts.num_samples,ts.num_sites,ts.num_trees)
