"""
Boundary D: the baseline alignment A, refined by re-aligning the splits of its
guide tree with the strict merge B.

  1. A is built once on the unique sequences (boundary.merge_a).
  2. Every unique split of the guide tree, in the original order, is re-aligned
     with boundary.merge_b. A change is accepted only if it strictly increases
     M - 2X - 4G on the unique sequences (M - matched pairs, X - mismatched pairs
     of bases, G - internal gap runs).
  3. Stop after the first pass without improvement, or after three passes.
     Duplicates are returned in the input order.

The refinement has two implementations with the same criterion: the plain one
(Python + split.so) and the SIMD one (refine_simd.so, AVX-512). The SIMD one is used
when it is built, the CPU supports it and the input is within its limits.
"""

import ctypes as C
import re
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import ordered, compact
from .boundary import merge_a, merge_b

N_PASS_MAX = 3
N_UNIQUE_SIMD_MAX = 255
LEN_UNIQUE_SIMD_MAX = 4 ** 10


# -------------------------
# SIMD kernel
# -------------------------

@lru_cache(None)
def kernel():
    """The SIMD refinement, or None if it cannot be used on this machine."""
    try:
        flags = set(Path('/proc/cpuinfo').read_text().split('flags', 1)[1].splitlines()[0].split())
        if not {'avx512f', 'avx512bw', 'avx512vl', 'avx512cd', 'avx512dq'} <= flags:
            return None
        fn = C.CDLL(str(Path(__file__).with_name('refine_simd.so'))).refine
    except (OSError, IndexError):
        return None
    fn.argtypes = [C.c_int, C.c_int, C.c_char_p, C.c_int] + [C.c_void_p] * 6
    fn.restype = C.c_int
    return fn


# -------------------------
# Score
# -------------------------

def matrix(rows):
    return np.frombuffer(''.join(rows).encode(), 'u1').reshape(len(rows), -1)

def metrics(rows):
    """[M - 2X - 4G, M, X, G, max runs in a row, width]"""
    a = matrix(rows)
    h = np.stack([(a == c).sum(0) for c in b'ACGT'])
    n = h.sum(0)
    m = int((h * (h - 1)).sum() // 2)
    d = int((n * (n - 1)).sum() // 2) - m
    o = a != 45
    runs = (o[:, 1:] & ~o[:, :-1]).sum(1) + o[:, 0]
    g = int(runs.sum()) - len(rows)
    return [m - 2 * d - 4 * g, m, d, g, int(runs.max()), a.shape[1]]

def trim(rows, group):
    """Rows of a group without the columns that are gaps in all of them."""
    mat = matrix([rows[i] for i in group])
    mask = (mat != 45).any(0)
    return {i: x.tobytes().decode() for i, x in zip(group, mat[:, mask])}


# -------------------------
# Baseline and refinement
# -------------------------

def baseline(raw):
    """Alignment A and its guide tree (the merges in the order they were done)."""
    tree = []
    def record(left, right, bg):
        tree.append((tuple(left), tuple(right)))
        return merge_a(left, right, bg)
    return ordered.progressive(raw, record, dense_factor=4), tree

def prepare(raw, a, tree):
    """Unique rows, index of every input row among them, unique splits of the tree."""
    xs = sorted(set(raw))
    pos = {x: i for i, x in enumerate(xs)}
    idx = [pos[x] for x in raw]
    rows = [a[idx.index(i)] for i in range(len(xs))]
    groups = []
    seen = set()
    universe = set(range(len(xs)))
    for pair in tree:
        for side in pair:
            other = universe.difference(side)
            if frozenset(side) in seen:
                continue
            groups.append((sorted(side), sorted(other)))
            seen.update((frozenset(side), frozenset(other)))
    assert len(groups) == max(0, 2 * len(xs) - 3)
    return rows, idx, groups

def simd_skip_reason(raw, rows):
    """Why the SIMD refinement cannot be used; None if it can."""
    if len(rows) > N_UNIQUE_SIMD_MAX:
        return 'unique>%d' % N_UNIQUE_SIMD_MAX
    if 'N' in ''.join(rows):
        return 'N'
    if sum(map(len, set(raw))) > LEN_UNIQUE_SIMD_MAX:
        return 'len>%d' % LEN_UNIQUE_SIMD_MAX
    if kernel() is None:
        return 'no_kernel'
    return None

def refine_plain(raw, a, tree):
    rows, idx, groups = prepare(raw, a, tree)
    score = metrics(rows)[0]
    changes = []
    values = [score]
    for _ in range(N_PASS_MAX):
        accepted = 0
        for l, r in groups:
            cand = merge_b(trim(rows, l), trim(rows, r), None)
            trial = [cand[i] for i in range(len(rows))]
            if trial == rows:
                continue
            value = metrics(trial)[0]
            if value > score:
                rows, score = trial, value
                accepted += 1
        changes.append(accepted)
        values.append(score)
        if not accepted:
            break
    return [rows[i] for i in idx], changes, values

def refine(raw, a, tree, info=None):
    """Refined alignment, accepted changes per pass, score after every pass.
    If info is a dict, the implementation used is recorded there."""
    rows, idx, groups = prepare(raw, a, tree)
    n = len(rows)
    width = len(rows[0])
    if not width or any(len(r) != width or r.replace('-', '') != seq for r, seq in zip(rows, sorted(set(raw)))):
        raise ValueError('Alignment and sequences disagree')
    if not all(l and r for l, r in groups):
        raise ValueError('Invalid split')

    reason = simd_skip_reason(raw, rows)
    if info is not None:
        info['impl'] = 'plain' if reason else 'simd'
        info['reason'] = reason or ''
    if reason:
        return refine_plain(raw, a, tree)

    masks = bytearray(n * len(groups))
    for k, (left, _) in enumerate(groups):
        for i in left:
            masks[k * n + i] = 1
    changes = (C.c_int * N_PASS_MAX)(*([-1] * N_PASS_MAX))
    values = (C.c_int64 * (N_PASS_MAX + 1))()
    output = C.create_string_buffer(n * sum(map(len, set(raw))))
    w = kernel()(n, width, ''.join(rows).encode(), len(groups), bytes(masks), ordered._bits,
                 compact._prefix, output, changes, values)
    if w < 1:
        raise RuntimeError('refinement failed')
    result = [output[i * w:(i + 1) * w].decode() for i in range(n)]
    valid = [x for x in changes if x >= 0]
    return [result[i] for i in idx], valid, list(values)[:len(valid) + 1]

def align(raw):
    """Boundary D of nonempty uppercase ACGTN strings; rows in the input order."""
    return refine(raw, *baseline(raw))[0]


# -------------------------
# One locus
# -------------------------

NOT_ACGTN = re.compile('[^ACGTN]')
MODES = ('D', 'Dplus')

def align_locus(seqs, *, mode='D'):
    """
    Boundary D (mode='D') or D followed by one pass of D+ (mode='Dplus', see
    extra_refine.py) of nonempty sequences, with the statistics for the log.
    Lower-case acgtn are aligned as upper-case; other letters (IUPAC codes) are aligned as N.
    The original letters are put back after.
    Returns (rows, info).
    """
    if mode not in MODES:
        raise ValueError('Unknown mode %r, expected one of %s' % (mode, ', '.join(MODES)))
    if not seqs or any(not s for s in seqs):
        raise ValueError('Expected nonempty sequences')
    # Lower-case letters (soft-masking) are the same bases: upper-cased before the rest becomes N.
    # The original letters, case included, are put back below (restore_letters).
    raw = [NOT_ACGTN.sub('N', s.upper()) for s in seqs]
    info = {'mode': mode, 'n': len(raw), 'n_unique': len(set(raw)), 'impl': '', 'reason': '',
            'passes': 0, 'accepted': 0, 't_a': 0., 't_refine': 0.}

    if len(set(raw)) == 1:
        # Nothing to align: every row is the same sequence
        rows = list(raw)
        info['impl'] = 'identical'
    else:
        t0 = time.perf_counter()
        a, tree = baseline(raw)
        t1 = time.perf_counter()
        rows, changes, _ = refine(raw, a, tree, info)
        t2 = time.perf_counter()
        info.update(passes=len(changes), accepted=sum(changes), t_a=t1 - t0, t_refine=t2 - t1)

    if mode == 'Dplus':
        rows = refine_dplus(raw, rows, info)

    rows = [restore_letters(r, s) if x != s else r for r, x, s in zip(rows, raw, seqs)]
    check_alignment(rows, seqs)
    return rows, info

def refine_dplus(raw, rows, info):
    """D+ on the unique rows (sorted(set(raw))), copies restored in the input order."""
    from .extra_refine import refine_rows, score, VERSION

    keys = sorted(set(raw))
    row_of = {}
    for x, r in zip(raw, rows):
        if row_of.setdefault(x, r) != r:
            raise ValueError('Copies of a sequence are aligned differently')
    unique = [row_of[x] for x in keys]
    info.update(dplus_version=VERSION, width_d=len(rows[0]))

    if len(keys) == 1:
        q = score(unique)
        info.update(width_dplus=len(rows[0]), q_before=q, q_after=q, dplus_changes=0,
                    dplus_windows=[], t_dplus=0.)
        return rows

    unique, stats = refine_rows(unique)
    if stats['q_after'] < stats['q_before']:
        raise RuntimeError('D+ decreased Q')
    pos = {x: k for k, x in enumerate(keys)}
    info.update(width_dplus=len(unique[0]), q_before=stats['q_before'], q_after=stats['q_after'],
                dplus_changes=stats['changes'], dplus_windows=stats['windows'],
                t_dplus=stats['t_dplus'])
    return [unique[pos[x]] for x in raw]

def restore_letters(row, seq):
    """Put the letters of seq into the non-gap positions of row."""
    a = np.frombuffer(row.encode(), 'u1').copy()
    a[a != 45] = np.frombuffer(seq.encode(), 'u1')
    return a.tobytes().decode()

def check_alignment(rows, seqs):
    if len(rows) != len(seqs):
        raise ValueError('Wrong number of rows in the alignment')
    if len(set(map(len, rows))) != 1:
        raise ValueError('Rows of the alignment have different lengths')
    for i, (row, seq) in enumerate(zip(rows, seqs), 1):
        if row.replace('-', '') != seq:
            raise ValueError('Ungapped row %d differs from its sequence' % i)
    if len(rows) > 0 and (matrix(rows) != 45).any(0).sum() != len(rows[0]):
        raise ValueError('Column with gaps only')
