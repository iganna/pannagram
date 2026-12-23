import json
names,examples=json.load(open("examples.json"))
seq=[{} for _ in examples]
for line in open("msa.tsv"):
 name,i,a,s=line.split()
 seq[int(i)-1][name]=s
for j,(s,e,l,r,m,*_) in enumerate(examples):
 a=l-10
 assert len(seq[j])==30
 for u,name in enumerate(names):
  row=seq[j][name]
  assert len(row)==r-l+21
  assert all((c!='-')==bool(m>>u&1) for c in row[s-a:e-a+1])
 print(j,s,e,l,r,[(name,row[s-a:e-a+1]) for name,row in seq[j].items() if row[s-a]=='-'])
seen=set()
for line in open("../../singer.vcf"):
 if line.startswith("#"):continue
 f=line.split();p=int(f[1])
 if p>922225:break
 for j,(s,e,l,r,*_) in enumerate(examples):
  if l-10<=p<=r+10:
   assert [seq[j][name][p-l+10] for name in names]==[f[3+int(x)] for x in f[9:]],p
   seen.add(p)
assert all(l in seen and r in seen for s,e,l,r,*_ in examples)
print(len(seen))
json.dump([names,examples,seq],open('aligned.json','w'))
