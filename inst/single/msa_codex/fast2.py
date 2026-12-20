"""S5 with indexed anchors, split bounds and fused pair statistics."""
import ctypes as C
from pathlib import Path
from itertools import combinations
from math import log2
from . import fast, adaptive

_stats=C.CDLL(str(Path(__file__).with_name('run_stats.so'))).run_stats
_stats.argtypes=[C.c_char_p,C.c_char_p,C.c_int]+[C.POINTER(C.c_int)]*3
_stats.restype=None

def quality(rows):
    width=len(rows[0])
    if any(len(r)!=width for r in rows) or width>=2**31:raise ValueError('invalid width')
    a,b,s=(C.c_int*width)(),(C.c_int*width)(),(C.c_int*4)()
    total=0.
    pairs=errors=0
    data=[(r.encode('ascii'),log2(width-r.count('-')+1)) for r in rows]
    for (x,lx),(y,ly) in combinations(data,2):
        _stats(x,y,width,a,b,s)
        n,e,i,j=s
        if not n:continue
        pairs+=n
        errors+=e
        price=sum(ly+log2(float(t)*(t+1)) for t in a[:i])
        price+=sum(lx+log2(float(t)*(t+1)) for t in b[:j])
        total+=2*n-adaptive.channel(n,e)-price
    return total,pairs,errors

def align(seqs):
    return fast.align(seqs,quality=quality)
