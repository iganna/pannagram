"""
Boundary D+: one pass over the unique rows of a D alignment. For every row i the
best window [l, r) is moved out of the columns it shares with the other rows:

  U - the letters of row i in the window, gaps in the other rows;
  V - the other rows in the window without their empty columns, gaps in row i;

and the window is replaced by U V or by V U. The change with the largest
strictly positive gain of Q = M - 2X - 4G is applied (at most one per row),
the next row sees the updated alignment. Ties: the shorter window, then the
smaller l, then U before V.

For a fixed row the gain of a window splits into a part of l and a part of r:

  dQ = sum(2 X_i[t] - M_i[t], l <= t < r) + 4 (H_new - H_old)

M_i, X_i - matching/mismatching pairs with row i; H - the sum over adjacent
columns of the number of rows occupied in both (G = cells - H - rows, the cells
do not change). So the best window of a row is found in O(L) with prefix sums
and a running maximum of the l-part.
"""

import time

import numpy as np

VERSION = 1
GAP = 45

# A C G T -> 0..3, everything else (N, gap) -> -1
_LUT = np.full(256, -1, dtype=np.int64)
for _k, _c in enumerate(b'ACGT'):
    _LUT[_c] = _k


# -------------------------
# Statistics of the alignment
# -------------------------

def matrix(rows):
    return np.frombuffer(''.join(rows).encode(), 'u1').reshape(len(rows), -1)

def score(rows):
    """Q = M - 2X - 4G, the same as refine.metrics(rows)[0]."""
    a = matrix(rows)
    h = np.stack([(a == c).sum(0) for c in b'ACGT']).astype(np.int64)
    n = h.sum(0)
    m = int((h * (h - 1)).sum() // 2)
    d = int((n * (n - 1)).sum() // 2) - m
    o = a != GAP
    runs = (o[:, 1:] & ~o[:, :-1]).sum(1) + o[:, 0]
    g = int(runs.sum()) - len(rows)
    return m - 2 * d - 4 * g

class Columns:
    """Per-column statistics of the whole alignment, shared by all rows."""
    def __init__(self, rows):
        self.a = matrix(rows)
        self.o = self.a != GAP
        k, L = self.a.shape
        self.L = L
        self.h = np.stack([(self.a == c).sum(0) for c in b'ACGT']).astype(np.int64)
        self.n_acgt = self.h.sum(0)
        self.n_occ = self.o.sum(0).astype(np.int64)
        # e[t]: rows occupied in both t-1 and t; no columns beyond the edges
        self.e = np.zeros(L + 1, dtype=np.int64)
        if L > 1:
            self.e[1:L] = (self.o[:, 1:] & self.o[:, :-1]).sum(0)


# -------------------------
# Gain of the windows of one row
# -------------------------

def prefix(x):
    out = np.zeros(len(x) + 1, dtype=np.int64)
    np.cumsum(x, out=out[1:])
    return out

class RowGain:
    """dQ(l, r) = F[r] + G[l] for both orders (UV, VU) of row i."""
    def __init__(self, cs, i):
        L = cs.L
        ai = cs.a[i]
        oi = cs.o[i].astype(np.int64)
        idx = np.arange(L)

        # ---- Pairs with row i ----
        ci = _LUT[ai]
        is_acgt = ci >= 0
        same = np.zeros(L, dtype=np.int64)
        same[is_acgt] = cs.h[ci[is_acgt], idx[is_acgt]]
        m_i = np.where(is_acgt, same - 1, 0)
        x_i = np.where(is_acgt, cs.n_acgt - same, 0)
        S = prefix(2 * x_i - m_i)

        # ---- Occupancy ----
        CI = prefix(oi)
        w = (cs.n_occ - oi) > 0                       # some other row is occupied
        CW = prefix(w.astype(np.int64))
        oi_ext = np.zeros(L + 2, dtype=np.int64)      # oi_ext[t + 1] = oi[t], zero outside
        oi_ext[1:L + 1] = oi

        # oe[t]: OTHER rows occupied in both t-1 and t
        oe = cs.e.copy()
        if L > 1:
            oe[1:L] -= oi[1:] & oi[:-1]

        # Columns of the other rows, compressed; pe[k]: other rows shared by the
        # compressed columns k-1 and k (they may be split by columns of row i only)
        cols = np.flatnonzero(w)
        pe = np.zeros(len(cols), dtype=np.int64)
        if len(cols) > 1:
            cp, cc = cols[:-1], cols[1:]
            pe[1:] = oe[cc]
            jump = np.flatnonzero(cc != cp + 1)
            if len(jump) > 0:
                qa, qb = cp[jump], cc[jump]
                pe[1 + jump] = ((cs.o[:, qa] & cs.o[:, qb]).sum(0)
                                - (cs.o[i, qa] & cs.o[i, qb]))
        PV = np.zeros(len(cols) + 1, dtype=np.int64)
        PV[:len(cols)] = np.cumsum(pe)
        PV[len(cols)] = PV[len(cols) - 1] if len(cols) else 0

        # Edge between the last V column and column r (order U V)
        w_ext = np.zeros(L + 2, dtype=bool)           # w_ext[t + 1] = w[t]
        w_ext[1:L + 1] = w
        r_all = np.arange(L + 1)
        edge_r = np.zeros(L + 1, dtype=np.int64)
        prev_w = w_ext[r_all]                         # w[r-1]
        edge_r[prev_w] = oe[r_all[prev_w]]
        here = ~prev_w & w_ext[r_all + 1] & (CW[r_all] >= 1)
        edge_r[here] = pe[CW[r_all[here]]]

        # Edge between column l-1 and the first V column (order V U)
        edge_l = np.zeros(L + 1, dtype=np.int64)
        here_w = w_ext[r_all + 1]                     # w[l]
        edge_l[here_w] = oe[r_all[here_w]]
        after = ~here_w & w_ext[r_all] & (CW[r_all] < len(cols))
        edge_l[after] = pe[np.minimum(CW[r_all[after]], max(len(cols) - 1, 0))]

        # Prefix of e: sum(e[l..r]) = EP[r + 1] - EP[l]
        EP = prefix(cs.e)

        pv_r = PV[np.maximum(CW - 1, 0)]
        base_r = S + 4 * CI - 4 + 4 * pv_r - 4 * EP[1:]
        base_l = -S - 4 * CI - 4 * PV[CW] + 4 * EP[:-1]
        self.F = (base_r + 4 * edge_r, base_r + 4 * oi_ext[1:])          # r = 0..L
        self.G = (base_l + 4 * oi_ext[:-1], base_l + 4 * edge_l)          # l = 0..L

        # Largest l allowed for r: the window has a letter of i and of another row
        last_i = np.maximum.accumulate(np.where(oi > 0, idx, -1))
        last_w = np.maximum.accumulate(np.where(w, idx, -1))
        self.bound = np.full(L + 1, -1, dtype=np.int64)
        self.bound[1:] = np.minimum(last_i, last_w)
        self.w = w

    def delta(self, l, r):
        """Gains (UV, VU) of a valid window [l, r)."""
        return tuple(int(self.F[f][r] + self.G[f][l]) for f in (0, 1))

    def best(self):
        """(dQ, l, r, first) of the best window, or None if no gain is positive."""
        r = np.flatnonzero(self.bound >= 0)
        if len(r) == 0:
            return None
        u = self.bound[r]
        cand = []
        for f in (0, 1):
            g = self.G[f]
            pm = np.maximum.accumulate(g)
            # The largest l with the running maximum: the shortest window for this r
            arg = np.maximum.accumulate(np.where(g == pm, np.arange(len(g)), -1))
            cand.append((self.F[f][r] + pm[u], arg[u], f))
        d = np.concatenate([c[0] for c in cand])
        l = np.concatenate([c[1] for c in cand])
        rr = np.concatenate([r, r])
        f = np.concatenate([np.full(len(r), c[2]) for c in cand])
        # Primary key last: largest dQ, shorter window, smaller l, U before V
        k = np.lexsort((f, l, rr - l, -d))[0]
        if d[k] <= 0:
            return None
        return int(d[k]), int(l[k]), int(rr[k]), bool(f[k] == 0)


# -------------------------
# The operation
# -------------------------

def split(rows, i, l, r, first):
    """Window [l, r) of row i replaced by U V (first=True) or V U."""
    q = rows[i][l:r].replace('-', '')
    a = matrix(rows)[:, l:r]
    others = np.delete(a, i, axis=0)
    keep = np.flatnonzero((others != GAP).any(0))
    if not q or len(keep) == 0:
        raise ValueError('empty group')
    out = []
    for j, s in enumerate(rows):
        u = q if j == i else '-' * len(q)
        v = '-' * len(keep) if j == i else a[j, keep].tobytes().decode()
        out.append(s[:l] + (u + v if first else v + u) + s[r:])
    return out

def refine_rows(rows):
    """
    One pass of D+ over unique rows (in their order).
    Returns (rows, info): Q before and after, the applied changes, the time.
    """
    t0 = time.perf_counter()
    rows = list(rows)
    q_before = score(rows)
    q = q_before
    changes = []
    if len(rows) > 1:
        cs = Columns(rows)
        for i in range(len(rows)):
            res = RowGain(cs, i).best()
            if res is None:
                continue
            dq, l, r, first = res
            new = split(rows, i, l, r, first)
            q_new = score(new)
            if q_new - q != dq:
                raise RuntimeError('D+ gain mismatch in row %d: expected %d, got %d' % (i, dq, q_new - q))
            rows, q = new, q_new
            changes.append({'row': i, 'l': l, 'r': r, 'order': 'UV' if first else 'VU', 'dQ': dq})
            cs = Columns(rows)
    info = {'version': VERSION, 'q_before': q_before, 'q_after': q, 'changes': len(changes),
            'windows': changes, 't_dplus': time.perf_counter() - t0}
    return rows, info
