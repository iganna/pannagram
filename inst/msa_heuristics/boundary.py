"""
Boundary merge of two profiles: a global profile alignment constrained by the
midpoints of collinear unique-word blocks.

The same merge builds the baseline alignment (A) and the strict re-alignment of
a split used by the refinement (B); only the scoring parameters differ.
"""

import ctypes as C
from functools import partial
from pathlib import Path

import numpy as np

from . import ordered, anchors, compact

# Global alignment of two profiles between two anchors (split.cpp)
_dp = C.CDLL(str(Path(__file__).with_name('split.so'))).solve
_dp.argtypes = [C.c_int, C.c_int, C.c_void_p, C.c_void_p, C.c_int] + [C.c_void_p] * 4

# Parameters of the baseline (A) and of the strict re-alignment (B)
PARAMS_A = dict(gap=4, penalty=1, weight=1.25, ext=.20)
PARAMS_B = dict(gap=4, penalty=2, weight=1.25, ext=0.0)


def costs(rows, g, weight):
    """Cost of a gap at every cut of a profile: higher where more rows continue."""
    # A single ungapped row has constant internal cut cost.
    if len(rows) == 1:
        row = next(iter(rows.values()))
        if '-' not in row:
            out = np.full(len(row) + 1, g * (1 + weight), dtype='d')
            out[0] = out[-1] = g
            return out
    a = np.frombuffer(''.join(rows.values()).encode(), 'u1').reshape(len(rows), -1) != 45
    support = (a[:, 1:] & a[:, :-1]).sum(0)
    out = np.empty(a.shape[1] + 1, dtype='d')
    out[0] = out[-1] = g
    out[1:-1] = g * (1 + weight * support / np.sqrt(len(rows)))
    return out


def consensus(ids, vocab):
    symbols = [max(range(4), key=c.__getitem__) if sum(c) else 4 for c in vocab]
    return bytes(symbols[i] for i in ids)


def merge(left, right, bg, gap, penalty, weight, ext):
    """Merge two aligned groups {id: row}; bg is not used (progressive() interface)."""
    a, va = ordered.profile(left)
    b, vb = ordered.profile(right)
    m, n = len(a), len(b)

    # Score of every pair of distinct columns
    scores = [[ext + ((1 + penalty) * sum(p * q for p, q in zip(x, y)) - penalty * sum(x) * sum(y)) / (len(left) * len(right))
               if sum(x) * sum(y) else ext for y in vb] for x in va]

    def diagonal(i, j, size):
        loss = 0.
        for t in range(size):
            loss += 1 + ext - scores[a[i + t]][b[j + t]]
            if loss > 2 * gap:
                return False
        return True

    if m == n and diagonal(0, 0, m):
        return {**left, **right}

    spans = anchors.blocks(consensus(a, va), consensus(b, vb), True, predict=compact.predict)
    # Encode two start coordinates and run length before fixing a midpoint.
    cost = np.log2(m * n * min(m, n)) if spans else 0
    spans = [(i, j, u, v) for i, j, u, v in spans if 2 * (u - i) > cost]
    cuts = [(i + (u - i) // 2, j + (v - j) // 2) for i, j, u, v in spans]
    w = len(vb)
    sa = None

    # ---- Pairs of matched columns, segment by segment between the cuts ----
    links = []
    i = j = 0
    for p, q in cuts + [(m, n)]:
        if p > i and q > j:
            if p - i == q - j and diagonal(i, j, p - i):
                links.extend(zip(range(i, p), range(j, q)))
            else:
                if sa is None:
                    sa = np.array(scores, 'd')
                    aa, bb = np.array(a, 'i'), np.array(b, 'i')
                    ca, cc = costs(left, gap, weight), costs(right, gap, weight)
                out = np.empty((min(p - i, q - j), 2), 'i')
                count = _dp(p - i, q - j, aa[i:].ctypes.data, bb[j:].ctypes.data, w, sa.ctypes.data,
                            ca[i:].ctypes.data, cc[j:].ctypes.data, out.ctypes.data)
                if count < 0:
                    raise MemoryError
                links.extend(zip((out[:count, 0][::-1] + i).tolist(), (out[:count, 1][::-1] + j).tolist()))
        if p < m:
            links.append((p, q))
        i, j = p + 1, q + 1

    # Code length for the positions of unconstrained matching runs.
    if not cuts and links:
        value = sum(scores[a[u]][b[v]] - ext for u, v in links)
        breaks = 0
        pi = pj = -1
        for u, v in links:
            breaks += int(u > pi + 1) + int(v > pj + 1)
            pi, pj = u, v
        breaks += int(pi < m - 1) + int(pj < n - 1)
        if value <= 0 or (breaks >= 2 and value * np.log(3) <= (breaks - 1) * np.log(max(m, n))):
            if n < m:
                return ordered.combine(right, left, n, m, [])
            return ordered.combine(left, right, m, n, [])
    return ordered.combine(left, right, m, n, links)


merge_a = partial(merge, **PARAMS_A)
merge_b = partial(merge, **PARAMS_B)
