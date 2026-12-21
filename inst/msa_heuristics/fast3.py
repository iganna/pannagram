"""Incremental pair scoring for profile merges."""
import ctypes as C
from math import log2
from itertools import combinations
from . import fast,adaptive
from .fast2 import _stats

class SplitScore:
    def __init__(self,rows):
        w=len(rows[0])
        if w>=2**31:raise ValueError('invalid width')
        self.w=w
        self.a,self.b,self.s=(C.c_int*w)(),(C.c_int*w)(),(C.c_int*4)()
        self.logs=[log2(w-r.count('-')+1) for r in rows]
        self.ids=list(combinations(range(len(rows)),2))
        data=[r.encode('ascii') for r in rows]
        self.base=[self.pair(data,i,j) for i,j in self.ids]
        self.initial=self.total(self.base)

    @staticmethod
    def total(values):
        # Use the original accumulation order even for unchanged pairs.
        result=0.
        for value in values:result+=value
        return result

    def pair(self,data,i,j):
        _stats(data[i],data[j],len(data[i]),self.a,self.b,self.s)
        n,e,u,v=self.s
        if not n:return 0.
        lx,ly=self.logs[i],self.logs[j]
        price=sum(ly+log2(float(t)*(t+1)) for t in self.a[:u])
        price+=sum(lx+log2(float(t)*(t+1)) for t in self.b[:v])
        return 2*n-adaptive.channel(n,e)-price

    def evaluate(self,rows,group):
        assert all(len(r)==len(rows[0])<=self.w for r in rows)
        data=[r.encode('ascii') for r in rows]
        side=set(group)
        return self.total(self.pair(data,i,j) if (i in side)!=(j in side) else old
                          for (i,j),old in zip(self.ids,self.base))

def align(seqs):
    return fast.align(seqs,scorer=SplitScore)
