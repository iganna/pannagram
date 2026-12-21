"""
align_locus(mode='Dplus') and the worker protocol: duplicates, IUPAC letters,
more than 64 rows, one unique sequence; mode D is unchanged by D+ requests on
the same worker (D, Dplus, D).

    python3 -I test_dplus_locus.py
"""
import json
import re
import random
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from msa_heuristics.refine import align_locus, metrics, NOT_ACGTN

rng = random.Random(11)

def mutate(x, n):
    for _ in range(n):
        k = rng.randrange(len(x))
        x = x[:k] + ''.join(rng.choices('ACGT', k=rng.randint(0, 30))) + x[k + rng.randint(0, 30):]
    return x or 'A'

def check(seqs):
    d, info_d = align_locus(seqs)
    p, info = align_locus(seqs, mode='Dplus')
    assert [r.replace('-', '') for r in p] == seqs
    assert len(set(map(len, p))) == 1
    # copies stay identical
    for s in set(seqs):
        assert len({r for r, x in zip(p, seqs) if x == s}) == 1
    raw = [NOT_ACGTN.sub('N', s) for s in seqs]
    unique = lambda rows: [dict(zip(raw, rows))[x] for x in sorted(set(raw))]
    norm = lambda rows: [re.sub('[^ACGTN-]', 'N', r) for r in rows]
    q_d = metrics(norm(unique(d)))[0]
    q_p = metrics(norm(unique(p)))[0]
    assert info['q_before'] == q_d and info['q_after'] == q_p >= q_d, (info, q_d, q_p)
    assert info['width_d'] == len(d[0]) and info['width_dplus'] == len(p[0])
    assert info['t_refine'] == info['t_refine'] and info['mode'] == 'Dplus'
    return info

n_changed = 0
base = ''.join(rng.choices('ACGT', k=300))
for _ in range(30):
    seqs = [mutate(base, rng.randint(1, 4)) for _ in range(rng.randint(2, 7))]
    seqs += rng.sample(seqs, rng.randint(0, 2))           # duplicates
    if rng.random() < .3:
        seqs[0] = seqs[0][:10] + 'R' + seqs[0][11:]          # IUPAC
    n_changed += check(seqs)['dplus_changes'] > 0
# an unrelated block in one row
seqs = [base, base[:100] + ''.join(rng.choices('ACGT', k=120)) + base[220:], base[:150] + base[160:]]
n_changed += check(seqs)['dplus_changes'] > 0
check([base[:80]] * 70 + [mutate(base[:80], 1) for _ in range(5)])  # more than 64 rows
info = check([base, base])                                          # one unique sequence
assert info['dplus_changes'] == 0
try:
    align_locus(['ACGT', 'ACG'], mode='E')
    raise AssertionError('unknown mode accepted')
except ValueError:
    pass
assert n_changed > 0

# ---- Worker: D, Dplus, D ----
worker = Path(__file__).resolve().parents[2] / 'msa_heuristics' / 'worker.py'
p = subprocess.Popen([sys.executable, '-I', '-B', str(worker)], stdin=subprocess.PIPE,
                     stdout=subprocess.PIPE, text=True)
def ask(request):
    p.stdin.write(request + '\n'); p.stdin.flush()
    return p.stdout.readline().rstrip('\n')
with tempfile.TemporaryDirectory() as tmp:
    out = []
    for mode in ('D', 'Dplus', 'D'):
        f = Path(tmp) / ('req_%d.txt' % len(out))
        f.write_text(''.join(s + '\n' for s in seqs))
        assert ask(str(f) if mode == 'D' else 'Dplus\t' + str(f)) == 'OK'
        stats = Path(str(f) + '.stats.json')
        assert stats.exists() == (mode == 'Dplus')
        if stats.exists():
            assert json.loads(stats.read_text())['mode'] == 'Dplus'
        out.append(f.read_text().splitlines())
    assert out[0] == out[2] == align_locus(seqs)[0]
    assert out[1] == align_locus(seqs, mode='Dplus')[0]
    bad = Path(tmp) / 'bad.txt'
    bad.write_text('ACGT\nACG\n')
    assert ask('E\t' + str(bad)).startswith('ValueError')
    assert ask('Dplus\t' + str(bad) + '\textra').startswith('ValueError')
    assert ask(str(bad)) == 'OK'                       # the worker is alive
p.stdin.close(); p.wait()
print('D+ locus and worker checks passed, %d inputs changed by D+' % n_changed)
