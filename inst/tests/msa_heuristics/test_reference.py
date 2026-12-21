"""
Boundary D against the reference alignments of the handoff (round1/abcd/data):
A, the refined rows, the accepted changes and the scores per pass.

    python3 -I test_reference.py <path to abcd/data> [--all] [--plain]

Without --all only seven control loci are checked. --plain forces the plain
refinement (the fallback path).
"""
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from msa_heuristics import refine as d

path = Path(sys.argv[1])
if '--plain' in sys.argv:
    d.kernel.cache_clear()
    d.kernel = lambda: None
if '--all' in sys.argv:
    files = sorted(path.glob('*.gz'))
    assert len(files) == 1257, len(files)
else:
    files = [path / ('chr' + k.replace('_', '_locus_') + '.gz')
             for k in ('12_6836', '15_14992', '16_4537', '02_81', '03_15919', '02_15737', '19_9401')]

for f in files:
    with gzip.open(f) as h:
        ref = json.load(h)
    a_ref, _, _, d_ref = ref['rows']
    raw = [s.replace('-', '') for s in a_ref]
    a, tree = d.baseline(raw)
    assert a == a_ref, f
    rows, changes, scores = d.refine(raw, a, tree)
    assert rows == d_ref and changes == ref['accepted'] and scores == ref['scores'], f
    print(f.stem, 'OK', flush=True)
print('%d reference loci passed' % len(files))
