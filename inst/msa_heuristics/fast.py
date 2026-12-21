"""Exact acceleration of S5 for DNA alignments."""
from math import log2,ceil
from time import perf_counter
from functools import reduce
from operator import or_
import numpy as np
from . import simple, joint, blockdp, haplo, overlap, ordered, niches

def index(seqs,k,intersect=np.intersect1d):
    if k>31 or any(set(s)-set('ACGT') for s in seqs):
        return joint.anchors(seqs,k)
    table=np.zeros(256,np.uint64)
    table[list(b'ACGT')]=range(4)
    unique=[]
    for s in seqs:
        x=table[np.frombuffer(s.encode(),'u1')]
        codes=np.zeros(max(0,len(s)-k+1),np.uint64)
        for t in range(k):
            codes <<= 2
            codes |= x[t:t+len(codes)]
        words,pos,count=np.unique(codes,return_index=True,return_counts=True)
        unique.append((words[count==1],pos[count==1]+k//2))
    pairs={}
    for i,(u,a) in enumerate(unique):
        for j in range(i+1,len(unique)):
            v,b=unique[j]
            _,p,q=intersect(u,v,assume_unique=True,return_indices=True)
            if len(p): pairs[i,j]=a[p],b[q]
    return pairs

def support(rows,pairs):
    cols=[np.flatnonzero(np.frombuffer(x.encode(),'u1')!=45) for x in rows]
    return sum(np.count_nonzero(cols[i][a]==cols[j][b]) for (i,j),(a,b) in pairs.items())

def refine(rows,pairs,quality=overlap.quality,scorer=None,limited=None,extended=True):
    if any(set(r)-set('ACGT-') or not r.strip('-') for r in rows):return rows
    mat=np.array([np.frombuffer(r.encode(),'u1') for r in rows])
    masks=[int.from_bytes(x.tobytes(),'little') for x in np.packbits(mat!=45,axis=1)]
    width=mat.shape[1]
    best=rows
    score=required=None
    for g in haplo.groups(mat):
        other=[i for i in range(len(rows)) if i not in g]
        # A profile retains every occupied column, so its width is a lower bound.
        if any(reduce(or_,(masks[i] for i in side)).bit_count()>=width
               for side in (g,other)):continue
        left,right=haplo.project(mat,list(g)),haplo.project(mat,other)
        shared=dict(extended=extended)
        if limited is not None:shared["limited"]=limited
        for mode in ((False,True) if extended else (False,)):
            out=blockdp.merge(left,right,{},monotone=mode,shared=shared,limit=width)
            if out is None:continue
            if score is None:
                cache=scorer(rows) if scorer else None
                score=cache.initial if cache else quality(rows)[0]
            value=cache.evaluate(out,g) if cache else quality(out)[0]
            if value<=score:continue
            if required is None:required=support(rows,pairs)
            if support(out,pairs)>=required:best,score=out,value
    return best

_cost=simple._cost
_merge=simple._merge
def _choose(seqs, proposals, pairs):
    """The last proposal sets hard bounds for both width and missing anchors."""
    order = sorted(range(len(seqs)), key=lambda i: (-len(seqs[i]),seqs[i]))
    pivot = max(range(len(seqs)), key=lambda i: (len(seqs[i]),seqs[i]))
    k = max(1, ceil(log2(len(seqs[pivot]))))
    states, width = joint.embed(proposals, pivot)
    bases = [np.frombuffer(s.encode(), 'u1') for s in seqs]
    matrix = np.zeros((len(seqs), width), dtype='u1')

    def put(i, path):
        matrix[i].fill(0)
        matrix[i, path] = bases[i]

    def load(state):
        for i, path in enumerate(state):
            put(i, path)

    costs = []
    for state in states:
        load(state)
        costs.append(_cost(matrix, state, pairs, k))
    _, limit, max_missing = costs[-1]
    seed = min((i for i,(_,w,m) in enumerate(costs) if w <= limit and m <= max_missing),
               key=lambda i: costs[i][0])
    best = costs[seed][0]
    chosen = states[seed].copy()
    load(chosen)
    candidates = []
    for i, seq in enumerate(bases):
        paths = joint.switches([state[i] for state in states], seq, matrix[pivot], k)
        candidates.append(list({p.tobytes(): p for p in paths}.values()))
    while True:
        before = best
        for i in order:
            winner = chosen[i]
            matrix[i].fill(0)
            covered = matrix.any(0)
            room = limit - np.count_nonzero(covered)
            for path in candidates[i]:
                if np.array_equal(path, winner) or len(path) - np.count_nonzero(covered[path]) > room:
                    continue
                put(i, path)
                chosen[i] = path
                cost, _, missing = _cost(matrix, chosen, pairs, k)
                if missing <= max_missing and cost < best:
                    best, winner = cost, path
            chosen[i] = winner
            put(i, winner)
        if best == before:
            break
    return [r.tobytes().replace(bytes(1), b'-').decode() for r in matrix[:, matrix.any(0)]]


def align(seqs, *, quality=overlap.quality,scorer=None,flanks=None,choose=_choose,dense_factor=2,intersect=np.intersect1d,merge=_merge,limited=None,extended=True):
    """Return MSA rows and stage times in seconds, as in fused.align."""
    start = perf_counter()
    seqs = list(seqs)
    progressive = ordered.progressive(seqs, merge, dense_factor=dense_factor)
    current, _ = niches.arrange(progressive, limit=512)
    first = perf_counter()
    proposals = [progressive]
    if len(seqs) > 1 and all('N' not in s for s in seqs):
        proposals.extend(flanks(seqs) if flanks else (overlap.place(seqs, right) for right in (False, True)))
    pairs = index(seqs,max(1,ceil(log2(max(map(len,seqs))))),intersect)
    base = choose(seqs, proposals + [current],pairs)
    second = perf_counter()
    rows = refine(base,pairs,quality,scorer,limited,extended)
    return rows, dict(niches=first-start, joint=second-first, block=perf_counter()-second)
