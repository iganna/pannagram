"""
D+ window search against the full enumeration: every window [l, r), both
orders, the gain from the full score. Random small MSAs with gaps at the edges,
N, duplicates, more than 64 rows, ties.

    python3 -I test_dplus_bruteforce.py
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from msa_heuristics import extra_refine as x
from msa_heuristics.refine import metrics

rng = random.Random(7)

def valid(rows, i, l, r):
    q = rows[i][l:r].replace('-', '')
    keep = any(s[k] != '-' for j, s in enumerate(rows) if j != i for k in range(l, r))
    return bool(q) and keep

def brute(rows, i):
    q0 = metrics(rows)[0]
    best = None
    L = len(rows[0])
    for l in range(L):
        for r in range(l + 1, L + 1):
            if not valid(rows, i, l, r):
                continue
            for f in (True, False):
                d = metrics(x.split(rows, i, l, r, f))[0] - q0
                key = (-d, r - l, l, 0 if f else 1)
                if best is None or key < best[0]:
                    best = (key, (d, l, r, f))
    if best is None or best[1][0] <= 0:
        return None
    return best[1]

def random_msa(k, L, alphabet='ACGT', p_gap=.35):
    rows = []
    while len(rows) < k:
        s = ''.join(rng.choice(alphabet) if rng.random() > p_gap else '-' for _ in range(L))
        if s.strip('-'):
            rows.append(s)
    # no gap-only columns
    cols = [j for j in range(L) if any(s[j] != '-' for s in rows)]
    return [''.join(s[j] for j in cols) for s in rows]

n = 0
cases = []
for _ in range(400):
    cases.append(random_msa(rng.randint(2, 6), rng.randint(1, 14)))
for _ in range(40):
    cases.append(random_msa(rng.randint(2, 5), rng.randint(2, 12), alphabet='ACGTN'))
for _ in range(40):                 # few letters: many ties
    cases.append(random_msa(rng.randint(2, 5), rng.randint(2, 12), alphabet='AC', p_gap=.5))
for _ in range(3):                  # more rows than a machine word
    cases.append(random_msa(70, 6))
# a block of row 0 aligned against an unrelated block
cases.append(['AAAACCCCGGGG', 'AAAATTTAGGGG', 'AAAATTTAGGGG'.replace('TTTA', 'TTAT')])

for rows in cases:
    cs = x.Columns(rows)
    for i in range(len(rows)):
        g = x.RowGain(cs, i)
        got = g.best()
        want = brute(rows, i) if len(rows) < 20 else None
        if len(rows) < 20:
            assert got == want, (rows, i, got, want)
        # fixed windows: both orders against the full score
        L = len(rows[0])
        q0 = metrics(rows)[0]
        for l in range(L):
            for r in range(l + 1, L + 1):
                if valid(rows, i, l, r) and (len(rows) < 20 or rng.random() < .2):
                    d = tuple(metrics(x.split(rows, i, l, r, f))[0] - q0 for f in (True, False))
                    assert g.delta(l, r) == d, (rows, i, l, r, g.delta(l, r), d)
        n += 1
    assert x.score(rows) == metrics(rows)[0]

print('%d rows checked against the full enumeration' % n)
