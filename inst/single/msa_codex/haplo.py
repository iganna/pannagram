"""Refine a multiple alignment by moving groups with shared gap boundaries."""
import numpy as np
from math import log2,ceil,isqrt
from . import overlap as ov, ordered as o, joint

def groups(m):
    # Each maximal interval with constant carriers induces an unordered split.
    present=m!=45
    cuts=np.r_[0,np.flatnonzero(np.any(np.diff(present,axis=1),axis=0))+1,m.shape[1]]
    mass={}
    for l,r in zip(cuts,cuts[1:]):
        mask=present[:,l]
        if mask.all() or not mask.any():continue
        side=tuple(np.flatnonzero(mask!=mask[0]).tolist())
        mass[side]=mass.get(side,0)+int(r-l)
    return sorted(mass,key=lambda g:-mass[g])

def project(m,ids):
    sub=m[ids]
    sub=sub[:,np.any(sub!=45,axis=0)]
    return {i:x.tobytes().decode() for i,x in zip(ids,sub)}

def merge(left,right,*,sparse=False,stats=None,max_width=None):
    # The short profile may switch once between the two terminal diagonals.
    # Maximize the sum of prefix and suffix gains over monotone junctions.
    a,va=o.profile(left);b,vb=o.profile(right)
    if len(a)>len(b):
        left,right=right,left
        a,b,va,vb=b,a,vb,va
    m,n=len(a),len(b)
    scores=[[log2(5)*sum(p*q for p,q in zip(x,y))/(sum(x)*sum(y))-1
             for y in vb] for x in va]
    gap=log2(2*n)
    radius=isqrt(m)
    import time
    t=time.perf_counter()
    if sparse:
        from .sparse import paths,join
        first,last=paths(a,b,va,vb,scores,gap,radius,stats)
    else:
        first=ov.corridor(a,b,scores,gap,0,radius)
        last=ov.corridor(a,b,scores,gap,n-m,radius)
    if stats is not None:stats.append(time.perf_counter()-t)
    if sparse:
        links=join(first,last,a,b,scores,gap)
        if max_width is not None and m+n-len(links)>max_width:
            if stats is not None:stats.append('fallback')
            return merge(left,right,stats=stats)
        merged=o.combine(left,right,m,n,links)
        return [merged[k] for k in range(len(merged))]
    def gain(links):
        total=0.;prev=None
        yield total
        for i,j in links:
            total+=scores[a[i]][b[j]]
            if prev:
                total-=gap*((abs(prev[0]-i)>1)+(abs(prev[1]-j)>1))
            prev=(i,j)
            yield total
    pref=list(gain(first))
    suff=list(gain(reversed(last)))[::-1]
    best=max((pref[-1],len(first),len(last)),(suff[0],0,0))
    u=0;top=(-float('inf'),0)
    for v,(i,j) in enumerate(last):
        while u<len(first) and first[u][0]<i and first[u][1]<j:
            u+=1
            top=max(top,(pref[u],u))
        if u:
            # Generic gap on both axes, then check boundary-adjacent cases.
            for t in (top[1],u):
                x,y=first[t-1]
                best=max(best,(pref[t]+suff[v]-gap*((i>x+1)+(j>y+1)),t,v))
    _,i,j=best
    merged=o.combine(left,right,m,n,first[:i]+last[j:])
    return [merged[k] for k in range(len(merged))]

def proposals(rows,*,sparse=False):
    m=np.array([np.frombuffer(r.encode(),'u1') for r in rows])
    for group in groups(m):
        a=project(m,list(group))
        b=project(m,[i for i in range(len(m)) if i not in group])
        yield group,merge(a,b,sparse=sparse,max_width=m.shape[1])

def compact_step(rows,*,sparse=True):
    """Try the highest-mass nontrivial split once. Return rows and status."""
    if not rows or len(set(map(len,rows)))!=1:
        raise ValueError('Expected rectangular MSA')
    seqs=[x.replace('-','') for x in rows]
    if any(not x or set(x)-set('ACGT') for x in seqs):
        return rows,'ambiguous or empty'
    m=np.array([np.frombuffer(r.encode(),'u1') for r in rows])
    group=next((g for g in groups(m) if min(len(g),len(rows)-len(g))>=2),None)
    if group is None:return rows,'no split'
    left=project(m,list(group))
    right=project(m,[i for i in range(len(rows)) if i not in group])
    return compact_profiles(rows,seqs,left,right,sparse=sparse)

def compact_profiles(rows,seqs,left,right,*,sparse):
    """Compare one profile proposal to the starting MSA."""
    w=len(rows[0])
    # Projecting a candidate back onto either side recovers that profile.
    if max(len(next(iter(x.values()))) for x in (left,right))>=w:
        return rows,'bound'
    out=merge(left,right,sparse=sparse)
    if len(out[0])>=w:return rows,'width'
    if ov.quality(out)[0]<=ov.quality(rows)[0]:return rows,'quality'
    before,after=ov.unique_support(seqs,[rows,out])
    if after<before:return rows,'anchors'
    return out,'accept'
