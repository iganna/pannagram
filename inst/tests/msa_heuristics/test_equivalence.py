"""
Boundary D: the SIMD and the plain refinement give the same result, A equals
the baseline, the bases are kept. Small and randomized cases with duplicates.

    python3 -I test_equivalence.py
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from msa_heuristics import refine as d, ordered
from msa_heuristics.boundary import merge_a

rng = random.Random(301)

def check(raw):
    a, tree = d.baseline(raw)
    assert a == ordered.progressive(raw, merge_a, dense_factor=4)
    x = d.refine_plain(raw, a, tree)
    y = d.refine(raw, a, tree)
    assert x == y, (raw, x, y)
    assert [r.replace('-', '') for r in y[0]] == raw

n = 0
for seqs in [['A'], ['A', 'A'], ['AT', 'TT', 'TT'], ['ANCG', 'AACG', 'ANC'], ['A', 'C', 'G', 'T'],
             ['A' * 200, 'A' * 199, 'A' * 100]]:
    check(seqs)
    n += 1
for _ in range(300):
    raw = []
    x = ''.join(rng.choices('ACGT', k=rng.randint(1, 240)))
    for i in range(rng.randint(2, 8)):
        if i and rng.random() < .2:
            raw.append(raw[-1])
            continue
        y = x
        for j in range(rng.randrange(1, 6)):
            k = rng.randrange(len(y))
            y = y[:k] + ''.join(rng.choices('ACGT', k=rng.randint(1, 13))) + y[k + rng.randint(0, 10):]
        raw.append(y)
    check(raw)
    n += 1

print('simd kernel:', 'yes' if d.kernel() else 'no')
print('%d equivalence checks passed' % n)
