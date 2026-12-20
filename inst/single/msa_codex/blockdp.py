"""Profile split refinement by exact DP over candidate conserved blocks."""
import ctypes as C
from pathlib import Path
from math import ceil,log2,isqrt
import numpy as np
from . import haplo as h
lib=C.CDLL(str(Path(__file__).with_name('block_dp.so')))
I=C.c_int
A=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
lib.block_chain.argtypes=[A,I,A,I,I,C.c_double,A,C.POINTER(I)]
lib.connect_blocks.argtypes=[I,I,A,A,I,np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS'),C.c_double,I,A,I,A,C.POINTER(C.c_longlong)]

lib.monotone_chain.argtypes=lib.block_chain.argtypes

def chain(x,y,k,gap,*,monotone=False):
    if monotone and len(x)>len(y):raise ValueError("short profile must come first")
    x,y=[np.ascontiguousarray(s,dtype=np.int32) for s in (x,y)]
    if not 1<=k<=31 or x.ndim!=1 or y.ndim!=1:raise ValueError('invalid block input')
    blocks=np.empty((min(len(x),len(y)),3),dtype=np.int32)
    total=I()
    fn=lib.monotone_chain if monotone else lib.block_chain
    t=fn(x,len(x),y,len(y),k,gap,blocks,C.byref(total))
    if t<0:raise MemoryError
    return blocks[:t][::-1].copy(),total.value

lib.both_chains.argtypes=lib.block_chain.argtypes+[A,C.POINTER(I)]

def _both(x,y,k,gap):
    assert len(x)<=len(y) and 1<=k<=31
    first=np.empty((len(x),3),dtype=np.int32)
    second=np.empty_like(first)
    total,count=I(),I()
    t=lib.both_chains(x,len(x),y,len(y),k,gap,first,C.byref(total),second,C.byref(count))
    if t<0:raise MemoryError
    return ((first[:t][::-1].copy(),second[:count.value][::-1].copy()),total.value)

def profile(rows):
    # Compress the four allele counts at each profile column.
    m=np.array([np.frombuffer(r.encode(),'u1') for r in rows.values()])
    freq=np.array([(m==c).sum(0) for c in b'ACGT'],dtype=np.int64)
    keys=(len(rows)+1)**np.arange(4,dtype=np.int64)@freq
    radix=len(rows)+1
    if radix**4<=max(len(keys),16384):
        used=np.flatnonzero(np.bincount(keys))
        lookup=np.empty(int(used[-1])+1,dtype=np.int32)
        lookup[used]=np.arange(len(used))
        ids=lookup[keys]
        vocab=(used[:,None]//(radix**np.arange(4)))%radix
    else:
        _,indices,ids=np.unique(keys,return_index=True,return_inverse=True)
        vocab=freq[:,indices].T
    return ids.astype(np.int32),vocab/vocab.sum(1,keepdims=True),freq.argmax(0).astype(np.int32)

def merge(left,right,info,*,monotone=False,shared=None,limit=None):
    if len(next(iter(left.values())))>len(next(iter(right.values()))):
        left,right=right,left
    if shared is None:shared={}
    if 'profiles' not in shared:
        shared['profiles']=profile(left),profile(right)
    (a,p,x),(b,q,y)=shared['profiles']
    m,n=len(a),len(b)
    gap=log2(2*n)
    k=max(1,ceil(log2(n)))
    if shared.get('extended'):
        if 'chains' not in shared:shared['chains']=_both(x,y,k,gap)
        options,total=shared['chains']
        blocks=options[int(monotone)]
    else:
        blocks,total=chain(x,y,k,gap,monotone=monotone)
    info.update(candidates=total,blocks=len(blocks),paired=int(blocks[:,2].sum()),short=m)
    if not len(blocks):return None
    if limit is not None:
        # Minimum width = n plus the total backward variation of offset.
        offsets=np.r_[0,blocks[:,1]-blocks[:,0],n-m]
        slack=limit-n-np.maximum(0,-np.diff(offsets)).sum()
        if slack<=0:return None
    if 'cores' in shared and np.array_equal(blocks,shared['cores']):return None
    shared['cores']=blocks
    scores=np.ascontiguousarray(log2(5)*(p@q.T)-1)
    out=np.empty((m,2),dtype=np.int32)
    cells=C.c_longlong()
    if limit is not None and 'limited' in shared:
        t=shared['limited'](m,n,a,b,len(q),scores,gap,isqrt(m),blocks,len(blocks),out,C.byref(cells),int(slack))
    else:
        t=lib.connect_blocks(m,n,a,b,len(q),scores,gap,isqrt(m),blocks,len(blocks),out,C.byref(cells))
    if t<0:raise RuntimeError('invalid block chain or insufficient memory')
    if limit is not None and m+n-t>=limit:return None
    info['cells_bound']=cells.value
    # Merge runs by slicing the original profile strings.
    links=list(zip(out[:t,0].tolist(),out[:t,1].tolist()))
    joined=h.o.combine(left,right,m,n,links)
    return [joined[i] for i in range(len(joined))]

def compact_step(rows):
    if not rows or len(set(map(len,rows)))!=1:raise ValueError('expected rectangular alignment')
    seqs=[x.replace('-','') for x in rows]
    if any(not x or set(x)-set('ACGT') for x in seqs):return rows,{'status':'ambiguous or empty'}
    mat=np.array([np.frombuffer(r.encode(),'u1') for r in rows])
    group=next((g for g in h.groups(mat) if min(len(g),len(rows)-len(g))>=2),None)
    if group is None:return rows,{'status':'no split'}
    left=h.project(mat,list(group))
    right=h.project(mat,[i for i in range(len(rows)) if i not in group])
    info=dict(group=group)
    width=mat.shape[1]
    if max(len(next(iter(x.values()))) for x in (left,right))>=width:return rows,dict(info,status='bound')
    out=merge(left,right,info)
    if out is None:return rows,dict(info,status='no blocks')
    info['proposed']=len(out[0])
    if len(out[0])>=width:return rows,dict(info,status='width')
    if h.ov.quality(out)[0]<=h.ov.quality(rows)[0]:return rows,dict(info,status='quality')
    before,after=h.ov.unique_support(seqs,[rows,out])
    if after<before:return rows,dict(info,status='anchors')
    return out,dict(info,status='accept')

def search(rows,*,extended=False,singletons=False):
    """Try monotone chains with extended=True. Single-row splits are independent."""
    if not rows or len(set(map(len,rows)))!=1:raise ValueError('expected rectangular alignment')
    seqs=[x.replace('-','') for x in rows]
    if any(not x or set(x)-set('ACGT') for x in seqs):return rows,dict(status='ambiguous or empty')
    mat=np.array([np.frombuffer(r.encode(),'u1') for r in rows])
    best=rows
    best_score=h.ov.quality(rows)[0]
    info=dict(status='unchanged',tested=0,passed=0)
    for group in h.groups(mat):
        if not singletons and min(len(group),len(rows)-len(group))<2:continue
        left=h.project(mat,list(group))
        right=h.project(mat,[i for i in range(len(rows)) if i not in group])
        if max(len(next(iter(x.values()))) for x in (left,right))>=mat.shape[1]:continue
        shared=dict(extended=extended)
        for mode in ((False,True) if extended else (False,)):
            diag=dict(monotone=mode)
            info['tested']+=1
            out=merge(left,right,diag,monotone=mode,shared=shared,limit=mat.shape[1])
            if out is None or len(out[0])>=mat.shape[1]:continue
            score=h.ov.quality(out)[0]
            if score<=best_score:continue
            before,after=h.ov.unique_support(seqs,[rows,out])
            if after<before:continue
            info['passed']+=1
            best,best_score=out,score
            info.update(diag,group=group,status='accept')
    return best,info
