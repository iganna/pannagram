"""One request at a time from the owning R worker."""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from msa_codex.single import align


def checked_alignment(seqs):
    for i, seq in enumerate(seqs, 1):
        if not re.fullmatch('[ACGTN]+', seq):
            raise ValueError(f'invalid DNA in row {i}, expected uppercase ACGTN')
    rows, _ = align(list(seqs))
    if len(rows) != len(seqs) or len(set(map(len, rows))) != 1:
        raise ValueError('incorrect alignment dimensions')
    for i, (row, seq) in enumerate(zip(rows, seqs), 1):
        if row.replace('-', '') != seq:
            raise ValueError(f'ungapped sequence differs in row {i}')
    if any(all(c == '-' for c in column) for column in zip(*rows)):
        raise ValueError('all-gap column')
    return rows


if __name__ == '__main__':
    for request in sys.stdin:
        try:
            path = Path(request.rstrip('\n'))
            rows = checked_alignment(path.read_text().splitlines())
            path.write_text(''.join(row + '\n' for row in rows))
            print('OK', flush=True)
        except Exception as exc:
            print(f'{type(exc).__name__}: {exc}'.replace('\n', ' '), flush=True)
