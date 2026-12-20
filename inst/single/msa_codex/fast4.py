"""Share identical flanking DP problems until the two placements diverge."""
from math import log2,isqrt
from . import fast,ordered,overlap
from .fast3 import SplitScore

def placements(seqs,register=overlap.register):
    order=sorted(range(len(seqs)),key=lambda i:(-len(seqs[i]),seqs[i]))
    states=[{order[0]:seqs[order[0]]}]*2
    for i in order[1:]:
        b,vb=ordered.profile({i:seqs[i]})
        previous=None
        for direction in (0,1):
            rows=states[direction]
            same=rows is previous
            if not same:
                a,va=ordered.profile(rows)
                symbols=[ordered.DNA[max(range(4),key=v.__getitem__)] for v in va]
                consensus=''.join(map(symbols.__getitem__,a))
                scores=[[log2(5)*sum(p*q for p,q in zip(x,y))/(sum(x)*sum(y))-1
                         if sum(x)*sum(y) else 0. for y in vb] for x in va]
                gap=log2(2*max(len(a),len(b)))
            offset=register(consensus,seqs[i],direction)
            if same and offset==last:
                states[1]=states[0]
            else:
                links=overlap.corridor(a,b,scores,gap,offset,isqrt(min(len(a),len(b))))
                states[direction]=ordered.combine(rows,{i:seqs[i]},len(a),len(b),links)
            previous,last=rows,offset
        if states[0]==states[1]:states[1]=states[0]
    return [[rows[i] for i in range(len(rows))] for rows in states]

def align(seqs):
    return fast.align(seqs,scorer=SplitScore,flanks=placements)
