"""
Check the output of comb_07_msa_heuristics against its inputs: one file per
locus, the genome names and their order, equal row lengths, no gap-only
columns, the flanks, and every row without gaps equal to its input sequence.

    python3 -I test_locus_files.py <inputs list> <outdir> [n_flank]
"""
import os
import sys

list_in, outdir = sys.argv[1], sys.argv[2]
n_flank = int(sys.argv[3]) if len(sys.argv) > 3 else 30

files = [ln.strip() for ln in open(list_in) if ln.strip()]
names = [os.path.basename(f) for f in files]
fhs = [open(f) for f in files]

n_locus = 0
while True:
    lines = [fh.readline() for fh in fhs]
    if all(x == '' for x in lines):
        break
    assert all(x != '' for x in lines), 'different number of lines'
    n_locus += 1
    seqs = [(nm, x.strip().upper()) for nm, x in zip(names, lines) if x.strip()]

    path = os.path.join(outdir, 'locus_%d.fasta' % n_locus)
    assert os.path.exists(path), path
    text = open(path).read().split('\n')
    if not seqs:
        assert open(path).read() == '', path
        continue
    heads = [t[1:] for t in text[0::2] if t]
    rows = [t for t in text[1::2]]
    rows = rows[:len(heads)]
    assert heads == [nm for nm, _ in seqs], path
    assert len(set(map(len, rows))) == 1, path
    for row, (nm, s) in zip(rows, seqs):
        assert row.replace('-', '') == s, (path, nm)
        assert row.startswith('A' * n_flank) and row.endswith('T' * n_flank), (path, nm)
    assert all(any(r[j] != '-' for r in rows) for j in range(len(rows[0]))), path

extra = [f for f in os.listdir(outdir) if f.startswith('locus_') and
         int(f.split('_')[1].split('.')[0]) > n_locus]
assert not extra, extra[:5]
print('%d loci OK' % n_locus)
