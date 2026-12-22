"""Accelerated S5 with rolling context counts and sorted anchor indices."""
import ctypes as C
from pathlib import Path
from math import ceil,log2
from . import anchors,ordered

_prefix=C.CDLL(str(Path(__file__).with_name('context_counts.so'))).prefix_bits
_prefix.argtypes=[C.c_char_p,C.c_int,C.c_int,C.POINTER(C.c_double)]

def predict(x):
    n=len(x)
    if 4 in x or n>4**10:return anchors.surprise(x)
    d=min(range(ceil(log2(n)/2)+1),key=lambda d:ordered._bits(x,n,d))
    out=(C.c_double*(n+1))()
    if _prefix(x,n,d,out):raise MemoryError
    return out

def _merge(left, right, bg):
    """Keep links only if they cost less than either context-only encoding."""
    from . import adaptive  # only the old align() needs it: a broken .so there must not break the import
    a, va = ordered.profile(left)
    b, vb = ordered.profile(right)
    bonus = [log2(1 + 1/p) for p in bg]

    def score(x, y):
        total = sum(x) * sum(y)
        return sum(u*v*z for u,v,z in zip(x,y,bonus)) / total - 1 if total else 0

    def consensus(ids, vocab):
        symbols = [max(range(4), key=c.__getitem__) if sum(c) else 4 for c in vocab]
        return bytes(symbols[i] for i in ids)

    def background(s):
        return -sum(log2(bg[z]) for z in s) - ordered.context_saving(s, bg)

    x, y = consensus(a, va), consensus(b, vb)
    m, n = len(a), len(b)
    scores = [[score(u, v) for v in vb] for u in va]
    links = anchors.bridge(a, b, x, y, scores, log2(2*max(m,n)), info=True,predict=predict)
    pairs = [(x[i], y[j]) for i,j in links if x[i] < 4 and y[j] < 4]
    if pairs:
        u, v = map(bytes, zip(*pairs))
        cost = ordered.description_bits(m,n,links) + adaptive.channel(len(pairs), sum(i != j for i,j in pairs))
        if cost >= min(background(u), background(v)):
            links = []
    else:
        links = []
    return ordered.combine(left, right, m, n, links)


def align(seqs):
    # The old variant of the aligner; imported here so that predict() and _prefix,
    # which the working aligner takes from this module, do not depend on these modules
    from . import fast,fast5,indexed
    from .fast3 import SplitScore
    return fast.align(seqs,scorer=SplitScore,flanks=indexed.placements,
                      choose=fast5._choose,dense_factor=4,intersect=indexed.intersect,
                      merge=_merge)
