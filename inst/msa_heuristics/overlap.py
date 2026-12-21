"""Alternative placements of tandem arrays anchored to a common flank."""
from pathlib import Path
import ctypes as C
from math import log2,ceil,isqrt
from collections import Counter
from . import ordered as o
from .adaptive import channel
from itertools import combinations
import numpy as np

_dp=C.CDLL(str(Path(__file__).with_name('overlap_dp.so'))).corridor
_dp.argtypes=[C.c_int,C.c_int,o.I,o.I,C.c_int,C.POINTER(C.c_double),
              C.c_double,C.c_int,C.c_int,o.I,o.I]
_dp.restype=C.c_double

def corridor(a,b,scores,gap,offset,radius):
    m,n=len(a),len(b)
    flat=[z for r in scores for z in r]
    count=C.c_int()
    buf=(C.c_int*(2*min(m,n)))()
    value=_dp(m,n,(C.c_int*m)(*a),(C.c_int*n)(*b),len(scores[0]),
              (C.c_double*len(flat))(*flat),gap,offset,radius,buf,C.byref(count))
    if value<0:raise MemoryError
    return [(buf[2*j],buf[2*j+1]) for j in reversed(range(count.value))]

def register(x,y,right):
    # Each word votes for the offset of its first or last copy.
    k=max(1,ceil(log2(max(len(x),len(y)))))
    def index(s):
        ids=range(len(s)-k+1)
        if not right:ids=reversed(ids)
        return {s[i:i+k]:i for i in ids}
    u,v=index(x),index(y)
    votes=Counter(v[w]-p for w,p in u.items() if w in v)
    end=len(y)-len(x) if right else 0
    return max(votes,key=lambda d:(votes[d],-abs(d-end)),default=end)

def place(seqs,right):
    order=sorted(range(len(seqs)),key=lambda i:(-len(seqs[i]),seqs[i]))
    rows={order[0]:seqs[order[0]]}
    for i in order[1:]:
        a,va=o.profile(rows)
        b,vb=o.profile({i:seqs[i]})
        symbols=[o.DNA[max(range(4),key=v.__getitem__)] for v in va]
        consensus=''.join(map(symbols.__getitem__,a))
        offset=register(consensus,seqs[i],right)
        scores=[[log2(5)*sum(p*q for p,q in zip(x,y))/(sum(x)*sum(y))-1
                 if sum(x)*sum(y) else 0. for y in vb] for x in va]
        gap=log2(2*max(len(a),len(b)))
        links=corridor(a,b,scores,gap,offset,isqrt(min(len(a),len(b))))
        rows=o.combine(rows,{i:seqs[i]},len(a),len(b),links)
    return [rows[i] for i in range(len(rows))]

def quality(rows):
    # Pairwise description gain relative to independent uniform bases.
    total=0.;pairs=errors=0
    for x,y in combinations([np.frombuffer(r.encode(),'u1') for r in rows],2):
        hit=(x!=45)&(y!=45)
        n=int(hit.sum())
        if not n:continue
        e=int(((x!=y)&hit).sum())
        pairs+=n
        errors+=e
        price=0.
        for a,b in [(x,y),(y,x)]:
            skipped=(a[b!=45]==45)
            edges=np.flatnonzero(np.diff(np.r_[False,skipped,False])).reshape(-1,2)
            price+=sum(log2(len(skipped)+1)+log2(float(t-s)*(t-s+1)) for s,t in edges)
        total+=2*n-channel(n,e)-price
    return total,pairs,errors

def repeat_signal(seq):
    """Dominant repeated-word distance with more support than a chance hit.
    A repeated long word is only a trigger to propose alternatives."""
    k=max(1,ceil(log2(len(seq))))
    prev={}
    c=Counter()
    for i in range(len(seq)-k+1):
        word=seq[i:i+k]
        if word in prev:c[i-prev[word]]+=1
        prev[word]=i
    return c.most_common(1)[0] if c else (0,0)

def unique_support(seqs,options,with_total=False,pair_counts=None):
    k=max(1,ceil(log2(max(map(len,seqs)))))
    idx=[]
    for s in seqs:
        seen={}
        for i in range(len(s)-k+1):
            w=s[i:i+k]
            seen[w]=-1 if w in seen else i+k//2
        idx.append({w:p for w,p in seen.items() if p>=0})
    maps=[[np.flatnonzero(np.frombuffer(x.encode(),'u1')!=45) for x in rows] for rows in options]
    total=0
    counts=[0]*len(options)
    for i,j in combinations(range(len(seqs)),2):
        words=idx[i].keys() & idx[j].keys()
        total+=len(words)
        if not words:continue
        a=np.fromiter((idx[i][z] for z in words),dtype=int)
        b=np.fromiter((idx[j][z] for z in words),dtype=int)
        hits=[]
        for t,cols in enumerate(maps):
            hits.append(int((cols[i][a]==cols[j][b]).sum()))
            counts[t]+=hits[-1]
        if pair_counts is not None:pair_counts.append(hits)
    return (counts,total) if with_total else counts

def verified(seqs,longest,alt):
    from .adaptive import accepted
    base=[bytes('ACGT'.index(x) for x in s) for s in seqs]
    bg=Counter(b''.join(base))
    freq=[(bg[x]+.5)/(sum(bg.values())+2) for x in range(4)]
    def supported(i):
        x,y=base[i],base[longest]
        if x==y:return True
        a,b=[np.frombuffer(alt[j].encode(),'u1')!=45 for j in (i,longest)]
        common=a&b
        links=list(zip((a.cumsum()[common]-1).tolist(),(b.cumsum()[common]-1).tolist()))
        return accepted(x,y,None,links,len(x),len(y),freq,True)
    return all(supported(i) for i in range(len(seqs)))

def try_array(seqs,cache):
    """Skip progressive alignment only for concordant flank and anchor evidence."""
    if len(seqs)<2 or any(not s or set(s)-set('ACGT') for s in seqs):return None
    longest=max(range(len(seqs)),key=lambda i:(len(seqs[i]),seqs[i]))
    n=len(seqs[longest])
    k=max(1,ceil(log2(n)))
    d,v=repeat_signal(seqs[longest])
    # A majority of word starts must agree on one non-overlapping lag.
    cache["signal"]=(d,v)
    if d<k or 2*v<=n-k+1:return None
    options=[place(seqs,r) for r in (False,True)]
    scores=[quality(x)[0] for x in options]
    cache["flanks"]=(options,scores)
    best=int(scores[1]>scores[0])
    alt=options[best]
    # No room for even half an extra copy in the span.
    if 2*(len(alt[0])-n)>=d:return None
    # Require a unique majority and Pareto dominance across genome pairs.
    pairs=[]
    support,total=unique_support(seqs,options,True,pairs)
    if not 2*support[1-best]<total<2*support[best]:return None
    if any(h[best]<h[1-best] for h in pairs):return None
    if scores[best]<=scores[1-best] or not verified(seqs,longest,alt):return None
    return alt,dict(lag=d,fast=True,flank_scores=scores,flank_support=support,
                    possible=total,choice=('left','right')[best])

def rescue(rows,cache=None):
    """Compare two flank hypotheses to the supplied MSA, without a reference."""
    seqs=[x.replace('-','') for x in rows]
    if len(seqs)<2 or any('N' in s or not s for s in seqs):return rows,{}
    longest=max(range(len(rows)),key=lambda i:(len(seqs[i]),seqs[i]))
    cache=cache or {}
    d,votes=cache.get("signal") or repeat_signal(seqs[longest])
    if not d or votes<ceil(log2(len(seqs[longest]))):return rows,{}
    if "flanks" in cache:
        flanks,values=cache["flanks"]
    else:
        flanks=[place(seqs,False),place(seqs,True)]
        values=[quality(x)[0] for x in flanks]
        cache["flanks"]=(flanks,values)
    options=[rows,*flanks]
    labels=['original','left','right']
    scores=[quality(rows)[0],*values]
    info=dict(lag=d,scores=scores,choice='original')
    if max(scores)<=scores[0]:return rows,info
    support=unique_support(seqs,options)
    info['support']=support
    for t in sorted([1,2],key=scores.__getitem__,reverse=True):
        if scores[t]<=scores[0] or support[t]<support[0]:continue
        alt=options[t]
        if verified(seqs,longest,alt):
            info['choice']=labels[t]
            return alt,info
    # Reconnect the opposite end when one-sided placement breaks
    # a shared terminal exact match. Keep the original acceptance tests.
    from os.path import commonprefix
    k=max(1,ceil(log2(len(seqs[longest]))))
    for t in sorted([1,2],key=scores.__getitem__,reverse=True):
        if scores[t]<=scores[0] or len(options[t][0])>=len(rows[0]):continue
        right=t==2
        end=commonprefix(seqs if right else [s[::-1] for s in seqs])
        n=len(end)
        if n<k or n>=min(map(len,seqs)):continue
        core=[s[n:] if right else s[:-n] for s in seqs]
        alt=[end+x if right else x+end[::-1] for x in place(core,right)]
        if len(alt[0])>=len(rows[0]):continue
        score=quality(alt)[0]
        if score<=scores[0]:continue
        hits=unique_support(seqs,[alt])[0]
        if hits<support[0] or not verified(seqs,longest,alt):continue
        info.update(choice=labels[t]+'_anchored',terminal=n,
                    anchored_score=score,anchored_support=hits)
        return alt,info
    return rows,info
