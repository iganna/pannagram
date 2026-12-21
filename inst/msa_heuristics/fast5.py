"""Incremental anchor constraints during coordinate descent."""
import numpy as np
from math import log2,ceil
from . import simple,fast,fast4,joint,adaptive
from .fast3 import SplitScore

def incident(paths,edges):
    return sum(int(np.count_nonzero(paths[i][a]!=paths[j][b])) for i,j,a,b in edges)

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
        costs.append(simple._cost(matrix, state, pairs, k))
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
    adjacency = [[] for _ in seqs]
    for (i,j),(a,b) in pairs.items():
        adjacency[i].append((i,j,a,b))
        adjacency[j].append((i,j,a,b))
    missing = costs[seed][2]
    while True:
        before = best
        for i in order:
            winner = chosen[i]
            matrix[i].fill(0)
            covered = matrix.any(0)
            room = limit - np.count_nonzero(covered)
            if len(candidates[i])==1 and np.array_equal(candidates[i][0],winner):
                put(i,winner)
                continue
            fixed = missing - incident(chosen,adjacency[i])
            for path in candidates[i]:
                if np.array_equal(path, winner) or len(path) - np.count_nonzero(covered[path]) > room:
                    continue
                chosen[i] = path
                trial = fixed + incident(chosen,adjacency[i])
                if trial > max_missing:
                    continue
                put(i, path)
                raw, width, _ = simple._cost(matrix, chosen, {}, k)
                cost = raw + trial/k * log2(width+1)
                if cost < best:
                    best, winner, missing = cost, path, trial
            chosen[i] = winner
            put(i, winner)
        if best == before:
            break
    return [r.tobytes().replace(bytes(1), b'-').decode() for r in matrix[:, matrix.any(0)]]


def align(seqs):
    return fast.align(seqs,scorer=SplitScore,flanks=fast4.placements,choose=_choose)
