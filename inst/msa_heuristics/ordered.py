"""Partial collinear MSA by progressive alignment of profiles."""
import ctypes as C
from collections import Counter
from itertools import combinations
from math import log2,ceil,comb
from pathlib import Path

_dp=C.CDLL(str(Path(__file__).with_name('chain.so'))).chain
_dp.restype=C.c_double
I=C.POINTER(C.c_int)
_dp.argtypes=[C.c_int,C.c_int,I,I,C.c_int,C.POINTER(C.c_double),C.c_double,C.c_void_p,I]
DNA='ACGT'

_fast=C.CDLL(str(Path(__file__).with_name('chain.so'))).bounded
_fast.restype=C.c_double
_fast.argtypes=[C.c_int,C.c_int,I,I,C.c_int,C.c_int,C.POINTER(C.c_double),
                C.c_double,I,C.POINTER(C.c_size_t)]

def chain(a,b,scores,cost,stats=None):
    """Exact local chain with certified bounds. Inputs are profile indices."""
    m,n=len(a),len(b)
    if not m or not n:return 0.,[]
    height,width=len(scores),len(scores[0])
    if (cost<0 or min(a)<0 or min(b)<0 or max(a)>=height or max(b)>=width
            or any(len(row)!=width for row in scores)):
        raise ValueError('Invalid profile indices, matrix or gap cost')
    flat=[v for row in scores for v in row]
    path=(C.c_int*(2*min(m,n)))()
    counters=(C.c_size_t*4)()
    value=_fast(m,n,(C.c_int*m)(*a),(C.c_int*n)(*b),height,width,
                (C.c_double*len(flat))(*flat),cost,path,counters)
    if value<0:raise MemoryError
    count,cells,storage,replay=counters
    if stats is not None:
        stats.update(full=m*n,cells=cells,trace_bytes=storage,replay=replay)
    return value,[(path[2*i],path[2*i+1]) for i in reversed(range(count))]

def dense_chain(a,b,scores,cost):
    m,n=len(a),len(b)
    trace=bytearray(m*n)
    end=(C.c_int*2)()
    flat=[v for row in scores for v in row]
    value=_dp(m,n,(C.c_int*m)(*a),(C.c_int*n)(*b),len(scores[0]),
              (C.c_double*len(flat))(*flat),cost,(C.c_ubyte*len(trace)).from_buffer(trace),end)
    if value<0:raise MemoryError
    i,j=end
    state=0
    links=[]
    while i and j:
        code=trace[(i-1)*n+j-1]
        state=state or (code&3)
        if not state:break
        if state==1:
            i-=1
            j-=1
            links.append((i,j))
            state=0
        elif state==2:
            i-=1
            if not code&4:state=0
        else:
            j-=1
            if not code&8:state=0
    return value,links[::-1]

def profile(rows):
    if len(next(iter(rows.values())))>=1024 and len(rows)<256:
        import numpy as np
        mat=np.array([np.frombuffer(r.encode(),'u1') for r in rows.values()])
        # Pack four counts in base R+1, preserving first occurrence order.
        radix=len(rows)+1
        keys=np.zeros(mat.shape[1],dtype=np.int64)
        for c in b'ACGT':
            keys*=radix
            keys+=(mat==c).sum(0)
        codes,first,inv=np.unique(keys,return_index=True,return_inverse=True)
        order=first.argsort()
        vocab=[tuple(int(z)//radix**i%radix for i in (3,2,1,0)) for z in codes[order]]
        return order.argsort()[inv.ravel()].tolist(),vocab
    vocab={}
    ids=[]
    for col in zip(*rows.values()):
        freq=(col.count('A'),col.count('C'),col.count('G'),col.count('T'))
        ids.append(vocab.setdefault(freq,len(vocab)))
    return ids, list(vocab)

def description_bits(m,n,links):
    """Prefix coding bound for a nonempty monotone path."""
    k=len(links)
    r=u=v=0
    for (i,j),(p,q) in zip(links,links[1:]):
        x,y=p>i+1,q>j+1
        u+=x
        v+=y
        r+=x or y
    # Start, number of pairs, number of breaks, their locations and types.
    # Positive skip vectors of length u and total <= m-k number C(m-k,u).
    return (log2(m*n*min(m,n))+log2((r+1)*(r+2))+
            log2(comb(k-1,r))+r*log2(3)+
            log2(comb(m-k,u))+log2(comb(n-k,v)))

_bits=C.CDLL(str(Path(__file__).with_name('chain.so'))).context_bits
_bits.argtypes=[C.c_char_p,C.c_int,C.c_int]
_bits.restype=C.c_double

def context_saving(symbols,bg):
    symbols=bytes(symbols)
    n=len(symbols)
    if n<2:return 0
    if max(symbols)>3:raise ValueError('Expected DNA indices')
    logs=[log2(p) for p in bg]
    independent=-sum(logs[x] for x in symbols)
    best=0
    for order in range(ceil(log2(n)/2)+1):
        bits=_bits(symbols,n,order)
        if bits<0:raise MemoryError
        best=max(best,independent-bits)
    return best

def reference_context(symbols,bg):
    """Bits saved by a context source over independent DNA on a consensus."""
    n=len(symbols)
    if n<2:return 0
    independent=-sum(log2(bg[x]) for x in symbols)
    best=0
    for order in range(ceil(log2(n)/2)+1):
        # Encode order with prior 1/((d+1)(d+2)), first d bases literally.
        bits=log2((order+1)*(order+2))+2*order
        counts={}
        for i in range(order,n):
            key=symbols[i-order:i]
            row=counts.get(key)
            if row is None:
                row=counts[key]=[1,1,1,1,4]
            x=symbols[i]
            bits+=log2(row[4]/row[x])
            row[x]+=2
            row[4]+=2
        best=max(best,independent-bits)
    return best

def merge(left,right,background):
    a,va=profile(left)
    b,vb=profile(right)
    # Copy a base or draw independently, with equal prior weight.
    bonus=[log2(1+1/p) for p in background]
    def score(x,y):
        total=sum(x)*sum(y)
        return sum(u*v*z for u,v,z in zip(x,y,bonus))/total-1 if total else 0
    scores=[[score(x,y) for y in vb] for x in va]
    m,n=len(a),len(b)
    value,links=chain(a,b,scores,log2(2*max(m,n)))
    evidence=sum(scores[a[i]][b[j]] for i,j in links)
    if links:
        def consensus(ids,vocab,axis):
            bases=[max(range(4),key=col.__getitem__) if sum(col) else None for col in vocab]
            return bytes(bases[ids[p[axis]]] for p in links if bases[ids[p[axis]]] is not None)
        saving=max(context_saving(consensus(a,va,0),background),
                   context_saving(consensus(b,vb,1),background))
        if evidence<=description_bits(m,n,links)+saving:links=[]
    return combine(left,right,m,n,links)

def combine(left,right,m,n,links):
    # Unlinked intervals on opposite sides have disjoint columns.
    rows={k:[] for k in (*left,*right)}
    # Copy whole diagonal runs, visiting every profile row only at breaks.
    i=j=0
    u=v=0
    for p,q in links+[(m,n)]:
        if p!=i or q!=j:
            for k,x in left.items():rows[k].extend((x[u:p],'-'*(q-j)))
            for k,y in right.items():rows[k].extend((y[v:j],'-'*(p-i),y[j:q]))
            u,v=p,q
        i,j=p+1,q+1
    for k,x in left.items():rows[k].append(x[u:])
    for k,y in right.items():rows[k].append(y[v:])
    return {k:''.join(parts) for k,parts in rows.items()}

def align(seqs):
    return progressive(seqs,merge)

def progressive(seqs,merge,*,dense_factor=2):
    if not seqs or any(not x or set(x)-set('ACGTN') for x in seqs):
        raise ValueError('Expected nonempty DNA strings (ACGTN)')
    # Unique sequences are sorted so input order and exact duplicates
    # cannot influence the tree or column frequencies.
    xs=sorted(set(seqs))
    counts=Counter(''.join(xs))
    bg=[(counts[x]+0.5)/(sum(counts[x] for x in DNA)+2) for x in DNA]
    k=max(1,ceil(log2(max(map(len,xs)))/2))
    sim={}
    # For dense short-word spaces compute multiset intersections on integer
    # histograms. Keep the sparse representation for large vocabularies.
    if 4**k<=dense_factor*max(map(len,xs)) and 'N' not in counts and k<=10:
        import numpy as np
        code=np.zeros(256,dtype=np.int32)
        code[list(b'ACGT')]=range(4)
        def histogram(x):
            digits=code[np.frombuffer(x.encode(),'u1')]
            ids=np.zeros(max(0,len(x)-k+1),dtype=np.int32)
            for pos in range(k):
                ids*=4
                ids+=digits[pos:pos+len(ids)]
            return np.bincount(ids,minlength=4**k)
        words=list(map(histogram,xs))
        for i,j in combinations(range(len(xs)),2):
            a,b=words[i],words[j]
            sim[i,j]=2*int(np.minimum(a,b).sum())/max(1,int(a.sum()+b.sum()))
    else:
        words=[Counter(x[i:i+k] for i in range(len(x)-k+1)) for x in xs]
        for i,j in combinations(range(len(xs)),2):
            a,b=words[i],words[j]
            sim[i,j]=2*sum((a&b).values())/max(1,sum(a.values())+sum(b.values()))
    groups={(i,):{i:x} for i,x in enumerate(xs)}
    def affinity(pair):
        a,b=pair
        return sum(sim[min(i,j),max(i,j)] for i in a for j in b)/(len(a)*len(b))
    while len(groups)>1:
        a,b=max(combinations(sorted(groups),2),key=affinity)
        groups[tuple(sorted(a+b))]=merge(groups.pop(a),groups.pop(b),bg)
    result=next(iter(groups.values()))
    by_seq={x:result[i] for i,x in enumerate(xs)}
    return [by_seq[x] for x in seqs]
