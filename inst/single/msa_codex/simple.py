"""S5: context-only progressive alignment, bounded ordering and path refinement."""
from math import ceil, log2
from time import perf_counter
import numpy as np
from . import adaptive, anchors, blockdp, joint, niches, ordered, overlap


def _merge(left, right, bg):
    """Keep links only if they cost less than either context-only encoding."""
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
    links = anchors.bridge(a, b, x, y, scores, log2(2*max(m,n)), info=True)
    pairs = [(x[i], y[j]) for i,j in links if x[i] < 4 and y[j] < 4]
    if pairs:
        u, v = map(bytes, zip(*pairs))
        cost = ordered.description_bits(m,n,links) + adaptive.channel(len(pairs), sum(i != j for i,j in pairs))
        if cost >= min(background(u), background(v)):
            links = []
    else:
        links = []
    return ordered.combine(left, right, m, n, links)


def _cost(matrix, paths, pairs, k):
    used = matrix[:, matrix.any(axis=0)]
    width = used.shape[1]
    present = used != 0
    size = int(present.sum())
    matches = np.maximum.reduce([(used == c).sum(0) for c in b'ACGTN'])
    residual = adaptive.channel(size, size - int(matches.sum()))
    gap_bits = 0.
    runs = 0
    for row in present:
        edges = np.flatnonzero(np.diff(np.r_[False, ~row, False])).reshape(-1, 2)
        lengths = np.diff(edges, axis=1).astype(float)
        runs += len(edges)
        gap_bits += float(np.log2(lengths * (lengths+1)).sum())
    gap_bits += runs * log2(width+1)
    missing = sum(int(np.count_nonzero(paths[i][a] != paths[j][b]))
                  for (i,j),(a,b) in pairs.items())
    bits = 2*width + residual + gap_bits + missing/k * log2(width+1)
    return bits, width, missing


def _choose(seqs, proposals):
    """The last proposal sets hard bounds for both width and missing anchors."""
    order = sorted(range(len(seqs)), key=lambda i: (-len(seqs[i]),seqs[i]))
    pivot = max(range(len(seqs)), key=lambda i: (len(seqs[i]),seqs[i]))
    k = max(1, ceil(log2(len(seqs[pivot]))))
    pairs = joint.anchors(seqs, k)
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


def align(seqs):
    """Return MSA rows and stage times in seconds, as in fused.align."""
    start = perf_counter()
    seqs = list(seqs)
    progressive = ordered.progressive(seqs, _merge)
    current, _ = niches.arrange(progressive, limit=512)
    first = perf_counter()
    proposals = [progressive]
    if len(seqs) > 1 and all('N' not in s for s in seqs):
        proposals.extend(overlap.place(seqs, right) for right in (False, True))
    base = _choose(seqs, proposals + [current])
    second = perf_counter()
    rows, _ = blockdp.search(base, extended=True, singletons=True)
    return rows, dict(niches=first-start, joint=second-first, block=perf_counter()-second)
