"""Experimental joint path selection in a common coordinate system."""
from math import log2,ceil
from itertools import combinations,permutations
import numpy as np
from . import overlap,adaptive

def paths(rows,pivot):
    # Reference bases are shared. Insertions from distinct proposals have
    # separate slots: the same insertion length is not evidence of homology.
    ref=np.frombuffer(rows[pivot].encode(),'u1')!=45
    return ref,[np.flatnonzero(np.frombuffer(x.encode(),'u1')!=45) for x in rows]

def embed(proposals,pivot):
    parts=[paths(rows,pivot) for rows in proposals]
    n=int(parts[0][0].sum())
    slots=np.zeros(n+1,dtype=int)
    for ref,_ in parts:
        slots+=np.bincount(ref.cumsum()[~ref],minlength=n+1)
    ends=slots.cumsum()+np.arange(n+1)
    start=ends-slots
    out=[]
    for ref,ids in parts:
        x=ref.cumsum()
        col=np.empty(len(x),dtype=int)
        col[ref]=ends[:-1]
        q=x[~ref]
        counts=np.bincount(q,minlength=n+1)
        col[~ref]=start[q]+np.arange(len(q))-(counts.cumsum()-counts)[q]
        start+=counts
        out.append([col[idx] for idx in ids])
    return out,int(ends[-1])

def anchors(seqs,k):
    unique=[]
    for s in seqs:
        seen={}
        for i in range(len(s)-k+1):
            w=s[i:i+k]
            if 'N' not in w:seen[w]=-1 if w in seen else i+k//2
        unique.append({w:v for w,v in seen.items() if v>=0})
    pairs={}
    for i,j in combinations(range(len(seqs)),2):
        words=unique[i].keys() & unique[j].keys()
        if words:
            pairs[i,j]=tuple(np.fromiter((unique[t][w] for w in words),int) for t in (i,j))
    return pairs

def switches(options,seq,template,k):
    # Optimal single crossover for fixed paths under an additive surrogate.
    # A mismatch costs log2(length) bits, an unpaired letter two bits.
    costs=[]
    for p in options:
        b=template[p]
        costs.append(np.r_[0,np.cumsum(np.where(b==0,2,np.where(b==seq,0,k)))])
    result=list(options)
    for i,j in permutations(range(len(options)),2):
        a,b=options[i],options[j]
        ok=(a[:-1]<b[1:])&(a[:-1]!=b[:-1])&(a[1:]!=b[1:])
        cuts=np.flatnonzero(ok)+1
        if not len(cuts):continue
        loss=costs[i][cuts]+costs[j][-1]-costs[j][cuts]
        cut=cuts[loss.argmin()]
        if loss.min()<min(costs[i][-1],costs[j][-1]):
            result.append(np.r_[a[:cut],b[cut:]])
    return result

def topology(m):
    # Four-gamete incompatibility of consecutive informative biallelic
    # splits on complete columns. A change point costs log2(width) bits.
    full=m[:,np.all(m!=0,axis=0)]
    diff=full!=full[:1]
    d=diff.sum(axis=0)
    sel=(d>=2)&(d<=len(m)-2)
    x=full[:,sel];mask=diff[:,sel]
    if not mask.size:return 0
    binary=np.all(~mask | (x==np.where(mask,x,0).max(axis=0)),axis=0)
    z=mask[:,binary]
    a,b=z[:,:-1],z[:,1:]
    return int(np.sum((a&b).any(0)&(a&~b).any(0)&(~a&b).any(0)))

def evaluate(m,chosen,pairs,k):
    used=m[:,m.any(0)]
    width=used.shape[1]
    present=used!=0
    counts=[(used==c).sum(0) for c in b'ACGTN']
    errors=int(present.sum()-np.maximum.reduce(counts).sum())
    # Expected cost when copying from a uniformly sampled other genome.
    # Where the donor has a gap the recipient emits a literal base.
    depth=present.sum(0)
    comparable=int((depth*(depth-1)).sum())
    mismatch=comparable-sum(int((c*(c-1)).sum()) for c in counts)
    literals=int((depth*(len(m)-depth)).sum())
    donor=(2*literals+adaptive.channel(comparable,mismatch))/max(1,len(m)-1)
    residual=adaptive.channel(int(present.sum()),errors)
    runs=0;gapbits=0.
    for row in present:
        edges=np.flatnonzero(np.diff(np.r_[False,~row,False])).reshape(-1,2)
        lengths=np.diff(edges,axis=1).astype(float)
        runs+=len(edges)
        gapbits+=float(np.log2(lengths*(lengths+1)).sum())
    gapbits+=runs*log2(width+1)
    missing=sum(int(np.count_nonzero(chosen[i][a]!=chosen[j][b])) for (i,j),(a,b) in pairs.items())
    conflicts=topology(used)
    bits=2*width+(residual+donor)/2+gapbits+(missing/k+conflicts)*log2(width+1)
    return dict(bits=bits,donor=donor,width=width,errors=errors,runs=runs,missing=missing,conflicts=conflicts)

def align(seqs,proposals=None,*,incumbent=None):
    """Select paths by strict coordinate descent. Returns rows and diagnostics."""
    if not seqs or any(not s or set(s)-set('ACGTN') for s in seqs):raise ValueError('Expected DNA')
    pivot=max(range(len(seqs)),key=lambda i:(len(seqs[i]),seqs[i]))
    if proposals is None:
        proposals=[adaptive.align(seqs)]
        if all('N' not in s for s in seqs) and len(seqs)>1:
            proposals.extend(overlap.place(seqs,r) for r in (False,True))
    if incumbent is not None:
        proposals=[*proposals,incumbent]
    for rows in proposals:
        if len(set(map(len,rows)))!=1 or [s.replace('-','') for s in rows]!=list(seqs):raise ValueError('invalid paths')
    k=max(1,ceil(log2(len(seqs[pivot]))))
    pairs=anchors(seqs,k)
    states,width=embed(proposals,pivot)
    bases=[np.frombuffer(s.encode(),'u1') for s in seqs]
    m=np.zeros((len(seqs),width),dtype='u1')
    def put(i,p):
        m[i].fill(0)
        m[i,p]=bases[i]
    initial=[]
    for state in states:
        for i,p in enumerate(state):put(i,p)
        initial.append(evaluate(m,state,pairs,k))
    # Constrained variant: upper bounds from the supplied feasible alignment.
    def feasible(score):
        if incumbent is None:return True
        return (score['missing']<=initial[-1]['missing'] and
                score['width']<=initial[-1]['width'])
    seed=min((i for i in range(len(states)) if feasible(initial[i])),key=lambda i:initial[i]['bits'])
    chosen=states[seed].copy()
    for i,p in enumerate(chosen):put(i,p)
    candidates=[switches([state[i] for state in states],b,m[pivot],k) for i,b in enumerate(bases)]
    # Equal coordinate paths have identical scores, including switch paths.
    for i,options in enumerate(candidates):
        seen=set()
        distinct=[]
        for j,path in enumerate(options):
            key=path.tobytes()
            if key not in seen:
                distinct.append((j,path))
                seen.add(key)
        candidates[i]=distinct
    trace=[initial[seed]]
    changes=[]
    while True:
        before=len(trace)
        for i in sorted(range(len(seqs)),key=lambda i:(-len(seqs[i]),seqs[i])):
            best=trace[-1];winner=chosen[i];label=None
            # With all other rows fixed, width is their union plus the
            # proposed bases outside that union. Reject infeasible paths early.
            m[i].fill(0)
            covered=m.any(0)
            room=initial[-1]['width']-np.count_nonzero(covered)
            for j,p in candidates[i]:
                if np.array_equal(p,winner):continue
                if incumbent is not None and len(p)-np.count_nonzero(covered[p])>room:continue
                put(i,p);chosen[i]=p
                score=evaluate(m,chosen,pairs,k)
                if feasible(score) and score['bits']<best['bits']:best,winner,label=score,p,j
            put(i,winner);chosen[i]=winner
            if label is not None:
                trace.append(best);changes.append((i,label))
        if before==len(trace):break
    rows=[row.tobytes().replace(b'\0',b'-').decode() for row in m[:,m.any(0)]]
    return rows,dict(seed=seed,initial=initial,trace=trace,changes=changes)
