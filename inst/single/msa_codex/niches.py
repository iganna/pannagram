"""Partial-order rendering of aligned sequences, optionally splitting weak bridges."""
from math import log2
from itertools import combinations
import numpy as np
from .adaptive import channel

def evidence(row,col):
    """Pairs of alignment-coordinate intervals supported in a two-row projection."""
    x,y=row!=45,col!=45
    idx=np.flatnonzero(x|y)
    both=(x&y)[idx]
    ends=np.flatnonzero(np.diff(np.r_[False,both,False])).reshape(-1,2)
    if not len(ends):return
    p=np.r_[0,x[idx].cumsum()]
    q=np.r_[0,y[idx].cumsum()]
    errs=np.r_[0,(row[idx]!=col[idx]).cumsum()]
    candidates=[]
    for a,b in ends:
        k=int(b-a)
        e=int(errs[b]-errs[a])
        bits=2*k-channel(k,e)-log2(k*(k+1))
        if bits>=0:candidates.append((int(a),int(b),bits))
    def volume(i,j):
        return (int(p[j]-p[i])+1)*(int(q[j]-q[i])+1)
    # A rejected island cannot serve as a flank for a second island.
    # Removal can only increase the nearest-flank volume.
    while candidates:
        kept=[]
        for t,(a,b,bits) in enumerate(candidates):
            before=candidates[t-1][1] if t else 0
            after=candidates[t+1][0] if t+1<len(candidates) else len(idx)
            if bits>=log2(min(volume(before,a),volume(b,after))):
                kept.append((a,b,bits))
        if len(kept)==len(candidates):break
        candidates=kept
    for a,b,_ in candidates:
        yield int(idx[a]),int(idx[b-1]+1)

def atoms(rows,split):
    """Intervals of aligned columns with a common membership bitmask."""
    n,m=rows.shape
    changed=np.flatnonzero(np.any(np.diff(rows!=45,axis=1),axis=0))+1
    events={int(i):[] for i in [0,*changed,m]}
    if split:
        for i,j in combinations(range(n),2):
            for l,r in evidence(rows[i],rows[j]):
                events.setdefault(l,[]).append((i,j))
                events.setdefault(r,[]).append((i,j))
    active=[0]*n
    cuts=sorted(events)
    blocks=[]
    for l,r in zip(cuts,cuts[1:]):
        for i,j in events[l]:
            active[i]^=1<<j
            active[j]^=1<<i
        rest=sum(1<<int(i) for i in np.flatnonzero(rows[:,l]!=45))
        while rest:
            mask=rest
            if split:
                mask=0
                todo=rest&-rest
                while todo:
                    v=todo&-todo
                    mask|=v
                    todo=(todo|active[v.bit_length()-1])&rest&~mask
            rest^=mask
            if blocks and blocks[-1][2]==mask and blocks[-1][1]==l:
                blocks[-1]=(blocks[-1][0],r,mask)
            else:blocks.append((l,r,mask))
    return blocks

def order(blocks,n,limit=4096,votes=None,trees=False):
    """Layered DP on order ideals of the path DAG."""
    incoming=[[] for _ in blocks]
    for (x,y),w in (votes or {}).items():
        incoming[y].append((1<<x,w))
    parents=[]
    children=[0]*len(blocks)
    ends=[0]*n
    for j,(_,_,mask) in enumerate(blocks):
        prev=0
        for i in range(n):
            if mask>>i&1:
                prev|=ends[i]
                ends[i]=1<<j
        parents.append(prev)
        while prev:
            bit=prev&-prev
            children[bit.bit_length()-1]|=1<<j
            prev^=bit
    ready=sum(1<<j for j,x in enumerate(parents) if not x)
    closed=[0]*len(blocks)
    for i,bit in enumerate(ends):
        if bit:closed[bit.bit_length()-1]|=1<<i
    full=(1<<n)-1
    states={(0,0,()):((0,0,0,0),ready,0,None)}
    peak=1
    for _ in blocks:
        new={}
        for (used,last,family),(score,available,open_rows,path) in states.items():
            choices=available
            while choices:
                bit=choices&-choices
                choices^=bit
                j=bit.bit_length()-1
                l,r,mask=blocks[j]
                missing=open_rows&~mask
                change=0
                next_family=family
                if trees:
                    x=min(mask,full^mask)
                    if x.bit_count()>=2 and (full^x).bit_count()>=2 and x not in family:
                        if any((x&y) and (x&~y) and (y&~x) and (full&~(x|y)) for y in family):
                            change=1
                            next_family=(x,)
                        else:next_family=tuple(sorted((*family,x)))
                value=(score[0]+sum(w for p,w in incoming[j] if not used&p),
                       score[1]+change,
                       score[2]+missing.bit_count()*(r-l),
                       score[3]+(missing&last).bit_count())
                nxt=used|bit
                key=nxt,mask,next_family
                if key in new and new[key][0]<=value:continue
                ready=available^bit
                todo=children[j]
                while todo:
                    v=todo&-todo
                    todo^=v
                    if not parents[v.bit_length()-1]&~nxt:ready|=v
                new[key]=value,ready,(open_rows|mask)&~closed[j],(j,path)
        peak=max(peak,len(new))
        if len(new)>limit:
            new=dict(sorted(new.items(),key=lambda x:x[1][0])[:limit])
        states=new
    best,_,_,path=min(states.values(),key=lambda v:v[0])
    ids=[]
    while path:
        j,path=path
        ids.append(j)
    return ids[::-1],best,peak

def arrange(rows,split=True,limit=4096,extra=(),trees=False):
    arr=np.array([np.frombuffer(s.encode(),'u1') for s in rows])
    blocks=atoms(arr,split)
    votes=witness_votes(rows,blocks,extra)
    ids,cost,peak=order(blocks,len(rows),limit,votes,trees)
    out=[''.join(s[a:b] if mask>>i&1 else '-'*(b-a)
                 for a,b,mask in (blocks[j] for j in ids)) for i,s in enumerate(rows)]
    assert [s.replace('-','') for s in out]==[s.replace('-','') for s in rows]
    return out,dict(votes=[(x,y,v) for (x,y),v in sorted(votes.items())],cost=cost,peak=peak,blocks=blocks,order=ids)

def carrier_intervals(rows):
    """Minimum number of contiguous intervals admitting a common split tree.

    Only nontrivial presence/absence splits are used. Coordinates are 0-based,
    half-open. Alternative longest-prefix choices can place boundaries differently.
    """
    full=(1<<len(rows))-1
    labels={}
    start=0
    family=set()
    prev=None
    for j,col in enumerate(zip(*rows)):
        if col not in labels:
            mask=sum(1<<j for j,x in enumerate(col) if x!='-')
            labels[col]=min(mask,full^mask)
        x=labels[col]
        if x==prev:continue
        prev=x
        if x.bit_count()<2 or (full^x).bit_count()<2 or x in family:continue
        if any((x&y) and (x&~y) and (y&~x) and (full&~(x|y)) for y in family):
            yield start,j,sorted(family)
            family=set()
            start=j
        family.add(x)
    yield start,len(rows[0]),sorted(family)

def witness_votes(rows,blocks,extra):
    """Orient otherwise incomparable blocks by exact words from other genomes.

    A word may be carried by several rows, but must map to a single base
    of a single block. Count one vote per ordered transition per unique
    witness, skipping a block when it appears in several disjoint runs.
    """
    from math import ceil
    from collections import Counter
    from itertools import groupby
    if not extra:return {}
    index={}
    k=ceil(log2(1+sum(len(r.replace('-','')) for r in rows)*max(map(len,extra)))/2)
    for i,row in enumerate(rows):
        for j,(a,b,mask) in enumerate(blocks):
            if not (mask>>i)&1:continue
            for p in range(a,b-k+1):
                w=row[p:p+k]
                if 'N' in w:continue
                key=(j,p)
                if index.setdefault(w,key)!=key:index[w]=None
    votes=Counter()
    for seq in set(extra):
        anchors=(index.get(seq[p:p+k]) for p in range(len(seq)-k+1))
        runs=[j for j,_ in groupby(hit[0] for hit in anchors if hit is not None)]
        counts=Counter(runs)
        unique=[j for j in runs if counts[j]==1]
        votes.update(zip(unique,unique[1:]))
    return dict(votes)

def coordinate_ranges(blocks,n):
    """Earliest and latest possible starts among all topological orders."""
    def prior(order):
        end=[0]*n
        costs={}
        for j in order:
            m=blocks[j][2]
            chain=0
            for i in range(n):
                if m>>i&1:chain|=end[i]
            length=0
            bits=chain
            while bits:
                bit=bits&-bits
                a,b,_=blocks[bit.bit_length()-1]
                length+=b-a
                bits^=bit
            costs[j]=length
            for i in range(n):
                if m>>i&1:end[i]=chain|(1<<j)
        return costs
    lo=prior(range(len(blocks)))
    right=prior(reversed(range(len(blocks))))
    total=sum(b-a for a,b,_ in blocks)
    return [(lo[i],total-right[i]-(b-a)) for i,(a,b,_) in enumerate(blocks)]

def align(seqs,repeat_rescue=False,fast_repeats=False,**kwargs):
    """Align raw rows, then render the partial order. Returns rows and metadata."""
    from .adaptive import align as adaptive
    if not repeat_rescue:return arrange(adaptive(seqs),**kwargs)
    from .overlap import rescue,try_array
    cache={}
    direct=try_array(seqs,cache) if fast_repeats else None
    proposal,info=direct if direct is not None else rescue(adaptive(seqs),cache)
    out,graph=arrange(proposal,**kwargs)
    graph['overlap']=info
    return out,graph
