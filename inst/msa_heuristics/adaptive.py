"""Experimental collinear DNA alignment with two-part conditional coding."""
from math import lgamma, log2, log, ceil, pi
from . import ordered as o
from collections import Counter
import numpy as np

def channel(n,errors):
    # Beta(1/2,1/2) mixture on the error probability. Each error has 3 letters.
    return ((lgamma(n+1)+log(pi)-lgamma(errors+.5)-lgamma(n-errors+.5))/log(2)
            +errors*log2(3))

def null_bits(x,bg):
    n=len(x)
    raw=-sum(log2(bg[z]) for z in x)
    bits=raw-o.context_saving(x,bg)
    # A periodic source codes its first d letters and uses the same
    # substitution channel as the cross-sequence predictor on the remainder.
    # Candidate lags are inferred from repeated words, charged in the code.
    k=max(1,ceil(log2(n)/2))
    prev={}
    lags=set()
    for i in range(0,n-k+1):
        w=x[i:i+k]
        j=prev.get(w)
        if j is not None:lags.add(i-j)
        prev[w]=i
    symbols=np.frombuffer(x,dtype=np.uint8)
    for d in sorted(lags):
        if 2*d>=bits:break
        if d>k*k:break
        errors=int(np.count_nonzero(symbols[:-d]!=symbols[d:]))
        bits=min(bits,log2(d*(d+1))+2*d+channel(n-d,errors))
    return bits

def motif_bits(x,positions):
    # The null independently encodes a phase template and substitutions.
    # Position is in the original sequence, not in the gapped subsequence.
    # The presence mask (which letters are compared) is given by the path.
    n=len(x)
    k=max(1,ceil(log2(n)/2))
    prev={}
    votes=Counter()
    for i in range(n-k+1):
        word=x[i:i+k]
        if word in prev:votes[i-prev[word]]+=1
        prev[word]=i
    idx=np.asarray(positions,dtype=np.intp)
    values=np.frombuffer(x,dtype=np.uint8)[idx].astype(np.intp)
    best=float('inf')
    for d,_ in votes.most_common(ceil(log2(n+1))):
        fixed=log2(d*(d+1))+2*d
        if fixed>=best:continue
        # Histogram of observed bases by phase, ignoring masked symbols.
        valid=values<4
        counts=np.bincount((idx[valid]%d)*4+values[valid],minlength=4*d)
        matches=int(counts.reshape(d,4).max(1).sum())
        best=min(best,fixed+channel(len(positions),len(positions)-matches))
    return best

def accepted(a,b,scores,links,m,n,bg,phase=False):
    if not links:return False
    pairs=[(a[i],b[j]) for i,j in links if a[i]<4 and b[j]<4]
    if not pairs:return False
    x,y=map(bytes,zip(*pairs))
    e=sum(u!=v for u,v in pairs)
    cost=o.description_bits(m,n,links)+channel(len(pairs),e)
    if min(null_bits(x,bg),null_bits(y,bg))<=cost:return False
    if phase:
        valid=[(i,j) for i,j in links if a[i]<4 and b[j]<4]
        if min(motif_bits(a,[i for i,j in valid]),motif_bits(b,[j for i,j in valid]))<=cost:
            return False
    return True

def merge(left,right,background,mode):
    a,va=o.profile(left)
    b,vb=o.profile(right)
    bonus=[log2(1+1/p) for p in background]
    def score(x,y):
        total=sum(x)*sum(y)
        return sum(u*v*z for u,v,z in zip(x,y,bonus))/total-1 if total else 0
    scores=[[score(x,y) for y in vb] for x in va]
    def consensus(ids,vocab):
        sym=[max(range(4),key=col.__getitem__) if sum(col) else 4 for col in vocab]
        return bytes(sym[i] for i in ids)
    x,y=consensus(a,va),consensus(b,vb)
    m,n=len(a),len(b)
    gap=log2(2*max(m,n))
    if mode=='mdl':
        links=o.chain(a,b,scores,gap)[1]
    else:
        from .anchors import propose,bridge
        if mode in ('bridge','info','phase'):
            links=bridge(a,b,x,y,scores,gap,mode!='bridge')
        elif mode=='new':links=propose(a,b,x,y,scores,gap)
        else:raise ValueError(mode)
    if not accepted(x,y,scores,links,m,n,background,mode=='phase'):links=[]
    return o.combine(left,right,m,n,links)

def align(seqs,mode='phase'):
    return o.progressive(seqs,lambda l,r,bg:merge(l,r,bg,mode))
