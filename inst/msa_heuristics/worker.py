"""
Boundary D for an R process: one request at a time.
A request is the path of a file with one sequence per line ("<path>", mode D)
or the mode and the path separated by a tab ("Dplus<TAB><path>"). The aligned
rows are written back to the same file, and OK (or the error) is printed.
In mode Dplus the statistics go to <path>.stats.json.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from msa_heuristics.refine import align_locus


def parse_request(request):
    fields = request.rstrip('\n').split('\t')
    if len(fields) == 1:
        mode, path = 'D', fields[0]
    elif len(fields) == 2 and fields[0] == 'Dplus':
        mode, path = fields
    else:
        raise ValueError('Wrong request, expected <path> or Dplus<TAB><path>')
    if not path or '\r' in path:
        raise ValueError('Wrong path in the request')
    return mode, Path(path)


if __name__ == '__main__':
    for request in sys.stdin:
        try:
            mode, path = parse_request(request)
            file_stats = Path(str(path) + '.stats.json')
            file_stats.unlink(missing_ok=True)
            rows, info = align_locus(path.read_text().splitlines(), mode=mode)
            if mode == 'Dplus':
                file_stats.write_text(json.dumps(info))
            path.write_text(''.join(row + '\n' for row in rows))
            print('OK', flush=True)
        except Exception as exc:
            print(f'{type(exc).__name__}: {exc}'.replace('\n', ' '), flush=True)
