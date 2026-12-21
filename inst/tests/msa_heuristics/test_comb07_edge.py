"""
comb_07_msa_heuristics on the edge cases: an empty locus, one sequence, a
sequence of flanks only, a locus of flanks only, IUPAC letters, duplicates,
lowercase; and a sequence without flanks, which must fail the step.

    python3 -I test_comb07_edge.py
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

script = Path(__file__).resolve().parents[2] / 'pangen' / 'comb_07_msa_heuristics.py'
checker = Path(__file__).resolve().parent / 'test_locus_files.py'
fa, ft = 'A' * 30, 'T' * 30

core = 'GCTAGCTTACGGATCCGATCGATCGGCTAGGCTTAACG'
loci = [
    ['', '', ''],                                                     # empty locus
    [fa + core + ft, '', ''],                                         # one sequence
    [fa + core + ft, fa + ft, fa + core[:20] + ft],                   # flanks only in one row
    [fa + ft, fa + ft, ''],                                           # flanks only everywhere
    [fa + core.replace('T', 'R', 1) + ft, fa + core + ft, fa + core[3:] + ft],  # IUPAC
    [fa + core + ft, fa + core + ft, fa + core[5:] + ft],             # duplicates
    [(fa + core + ft).lower(), fa + core[:-4] + ft, ''],              # lowercase
]

def run(loci, tmp):
    files = []
    for k in range(3):
        f = os.path.join(tmp, 'g%d' % k)
        with open(f, 'w') as fh:
            fh.write(''.join(locus[k] + '\n' for locus in loci))
        files.append(f)
    lst = os.path.join(tmp, 'list.txt')
    open(lst, 'w').write('\n'.join(files) + '\n')
    out = os.path.join(tmp, 'out')
    p = subprocess.run([sys.executable, '-I', str(script), '--inputs-list', lst, '--outdir', out,
                        '--threads', '2', '--uppercase', '--strip-spaces', '--log.level', '0'],
                       capture_output=True, text=True)
    return p, lst, out

with tempfile.TemporaryDirectory() as tmp:
    p, lst, out = run(loci, tmp)
    assert p.returncode == 0, p.stderr
    c = subprocess.run([sys.executable, '-I', str(checker), lst, out], capture_output=True, text=True)
    assert c.returncode == 0, c.stdout + c.stderr
    rows = open(os.path.join(out, 'locus_3.fasta')).read().split('\n')[1::2]
    assert rows[1] == fa + '-' * (len(rows[0]) - 60) + ft, rows
    assert open(os.path.join(out, 'locus_4.fasta')).read() == '>g0\n%s\n>g1\n%s\n' % (fa + ft, fa + ft)
    assert 'R' in open(os.path.join(out, 'locus_5.fasta')).read()

with tempfile.TemporaryDirectory() as tmp:
    p, lst, out = run(loci + [[core, fa + core + ft, '']], tmp)
    assert p.returncode == 1, (p.returncode, p.stderr)
    assert 'ERROR locus 8' in p.stdout + p.stderr and 'no flanks' in p.stdout + p.stderr, p.stdout + p.stderr
    assert not os.path.exists(os.path.join(out, 'locus_8.fasta'))

print('comb_07 edge cases passed')
