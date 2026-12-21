"""
D+ against the reference windows of the handoff (Dplus_extra/local.tsv): the
gain of every fixed window, and the best window found automatically on the
same alignment and row is not worse.

    python3 -I test_dplus_reference.py <local.tsv> <extra1_eval directory>
"""
import csv
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from msa_heuristics import extra_refine as x

table, root = Path(sys.argv[1]), Path(sys.argv[2])
counts = {}
for d in csv.DictReader(table.open(), delimiter='\t'):
    key, n = d['key'] + '.gz', d['sweep']
    path = root / 'data' / key if n == '3' else root / 'passes' / 'results' / key
    with gzip.open(path) as f:
        data = json.load(f)
    y = data if n == '3' else data[2]['10']
    rows = list({s.replace('-', ''): s for s in y}.values())
    i = rows.index(y[int(d['row0'])])
    g = x.RowGain(x.Columns(rows), i)
    got = max(g.delta(int(d['start']) - 1, int(d['end'])))
    assert got == int(d['delta_Q']) > 0, (key, n, got, d)
    best = g.best()
    assert best is not None and best[0] >= got, (key, n, best, got)
    counts[n] = counts.get(n, 0) + 1
print(counts)
