"""Run with python3 tests/single_pipeline.py against an installed pannagram."""
from pathlib import Path
import subprocess
import sys
import tempfile

scripts = Path(subprocess.check_output(
    ['Rscript', '-e', 'cat(system.file("pangen", package="pannagram", mustWork=TRUE))'],
    text=True))
sys.path.insert(0, str(scripts))
from comb_07_mafft import process_one_locus
from comb_09_mafft_combine import read_one_line_fasta


def run(root, cores, fail=False):
    result = subprocess.run([
        'Rscript', str(scripts / 'comb_08_mafft2.R'), '--refiner', 'single',
        '--cores', str(cores), '--path.mafft.in', 'large_1_1_second/',
        '--path.mafft.out', 'aln/', '--path.log', 'log/'
    ], cwd=root, capture_output=True, text=True)
    if fail:
        assert result.returncode and 'large_1_1_second/locus_3.fasta' in result.stderr, result
        assert 'invalid DNA' in result.stderr, result
    else:
        assert result.returncode == 0, result


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    second, out, log = root/'large_1_1_second', root/'aln', root/'log'
    for folder in (second, out, log):
        folder.mkdir()
    ids = ['a', 'b', 'c', 'drop']
    cores = ['ACGT'*300, 'ACGT'*300, 'TGCN'*300, 'N'*1200]
    seqs = ['A'*30 + s + 'T'*30 for s in cores]
    for key, seq in zip(ids, seqs):
        (root/key).write_text(seq + '\n\n' + seq + '\n')
    (root/'input.txt').write_text(''.join(f'{root/key}\n' for key in ids))
    assert process_one_locus(1, ids, seqs, str(out), str(second), 'mafft',
                             'mafft', 'famsa', 60, True, True) == (1, 'bad')
    assert (second/'locus_1.fasta').read_text().count('>') == 4
    (second/'locus_2.fasta').write_text('>a\n' + 'A'*67 + '\n>b\n' + 'N'*70 + '\n')
    bad = second/'locus_3.fasta'
    bad.write_text('>a\n' + 'A'*80 + '\n>b\n' + 'X'*80 + '\n')
    (log/'core_1.log').write_text('Done: locus_1\n')
    run(root, 2, fail=True)
    assert not (out/'locus_3_aligned.fasta').exists()
    assert not any('Done: single/locus_3' in f.read_text() for f in log.glob('core*'))
    first = out/'locus_1_aligned.fasta'
    before = first.stat().st_mtime_ns
    bad.write_text((second/'locus_1.fasta').read_text())
    run(root, 1)
    assert first.stat().st_mtime_ns == before
    assert not (out/'locus_2_aligned.fasta').exists()
    assert first.read_bytes() == (out/'locus_3_aligned.fasta').read_bytes()
    rows = read_one_line_fasta(first)
    assert list(rows) == ids[:3]
    assert [s.replace('-', '') for s in rows.values()] == cores[:3]
    subprocess.run([sys.executable, str(scripts/'comb_09_mafft_combine.py'),
                    '-d', 'aln', '-o', 'combined'], cwd=root, check=True)
    for key, row in rows.items():
        assert (root/'combined'/f'{key}.txt').read_text().splitlines() == [row, '', row]
    print('PASS selection, filtering, retry, resume, combine')
