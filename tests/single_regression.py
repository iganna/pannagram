"""Usage: python3 tests/single_regression.py handoff output_directory cores"""
import json
from pathlib import Path
import subprocess
import sys
import time

handoff = Path(sys.argv[1]).resolve()
root = Path(sys.argv[2]).resolve()
workers = int(sys.argv[3])
root.mkdir(parents=True, exist_ok=False)
inputs = root/'large_1_1_second'
outputs = root/'large_1_1_aln'
actual = root/'actual'
for directory in (inputs, outputs, actual):
    directory.mkdir()
for src in (handoff/'inputs').glob('*.json'):
    with (inputs/(src.stem+'.fasta')).open('w') as stream:
        for name, seq in json.loads(src.read_text()).items():
            # Restore synthetic flanks for the normal R cleanup.
            print('>'+name, 'A'*30 + seq + 'T'*30, sep='\n', file=stream)

script = subprocess.check_output([
    'Rscript', '-e', 'cat(system.file("pangen/comb_08_mafft2.R", package="pannagram", mustWork=TRUE))'
], text=True)
start = time.monotonic()
subprocess.run(['Rscript', script, '--refiner', 'single', '--cores', str(workers),
                '--path.mafft.in', inputs.name+'/', '--path.mafft.out', outputs.name+'/',
                '--path.log', 'log/', '--log.level', '2'], check=True, cwd=root)
print(f'{workers} workers: {time.monotonic()-start:.3f}s', flush=True)
width = 0
for path in outputs.glob('*_aligned.fasta'):
    key = path.name.removesuffix('_aligned.fasta')
    (actual/(key+'.fasta')).hardlink_to(path)
    width += len(path.read_text().splitlines()[1])
subprocess.run([sys.executable, handoff/'check.py', '--actual', actual], check=True)
assert width == 1830065, width
print('Total width', width)
