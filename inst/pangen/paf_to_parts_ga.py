#!/usr/bin/env python3
"""
Whole-genome FastGA for the parts step (query_03_blast_parts_ga.sh).

BLAST aligned every ~1 kb part of the query to every reference chromosome. FastGA
is fast on whole genomes but slow on many short sequences, and it pays a fixed
cost (a pass over both k-mer indexes) per call. So FastGA is run ONCE: all query
chromosomes against all reference chromosomes. Its long alignments are then cut
back into the parts, so that synteny_01 gets exactly what it got from BLAST:

    <out>/<acc>_<i_acc>_<i_ref>.txt, BLAST outfmt
    6 qseqid qstart qend sstart send pident length qseq sseq sseqid

    qseqid       the part name, acc_<acc>|chr_<i>|part_<k>|<beg>
    qstart/qend  1-based, inside the part (synteny_01 adds <beg> - 1)
    sstart/send  1-based on the reference chromosome, sstart > send on minus
    qseq/sseq    the aligned strings of the piece, query on the plus strand

The parts are read from the parts files, so whatever query_02 did (the purged
repeats are absent, overlapping parts with part.step are cut independently) is
respected. A piece of an alignment is trimmed to start and end on an aligned pair
of bases, as BLAST hits do. Per part and reference chromosome the best -max_hsps
pieces are kept (score = matches - mismatches - gap columns), as blastn -max_hsps.

Subcommands
  prep   write the query and the reference genomes for FastGA
         (query chromosomes renamed Q|<acc>|<i>, reference R|<i>; the original
         reference names are kept in a table to restore sseqid)
  split  read FastGA -pafS from stdin and write the per-pair tables

Tasks file (tab-separated, one line per output table):
  acc  i_acc  i_ref  out_file
"""

import argparse
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paf_to_blast_ga import aln_from_cs, revcomp  # noqa: E402


# ----------------------------------------------------------------------------
#  fasta helpers
# ----------------------------------------------------------------------------

def read_fasta_records(path):
    """(name, sequence) of every record; name = first word of the header."""
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name = line[1:].split()[0] if line[1:].strip() else ''
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, ''.join(chunks)


def write_record(f, name, seq, width=80):
    f.write('>%s\n' % name)
    for k in range(0, len(seq), width):
        f.write(seq[k:k + width] + '\n')


def read_tasks(path):
    tasks = []
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            acc, i_acc, i_ref, out = line.rstrip('\n').split('\t')
            tasks.append((acc, int(i_acc), int(i_ref), out))
    return tasks


def parts_file(path_parts, acc, i_acc):
    return os.path.join(path_parts, '%s_chr%d.fasta' % (acc, i_acc))


def chrom_file(path_chrom, name, i):
    return os.path.join(path_chrom, '%s_chr%d.fasta' % (name, i))


# ----------------------------------------------------------------------------
#  prep
# ----------------------------------------------------------------------------

def prep(args):
    tasks = read_tasks(args.tasks)

    # ---- Query: every chromosome that has parts ----
    n_q = 0
    with open(args.out_query, 'w') as fq:
        for acc, i_acc in sorted({(t[0], t[1]) for t in tasks}):
            f_parts = parts_file(args.path_parts, acc, i_acc)
            first_part = None
            if os.path.exists(f_parts):
                for name, seq in read_fasta_records(f_parts):
                    first_part = (name, seq)
                    break
            if first_part is None:          # empty chromosome or every part purged
                continue
            recs = list(read_fasta_records(chrom_file(args.path_chrom, acc, i_acc)))
            if not recs or not recs[0][1]:
                continue
            seq = recs[0][1]
            # Mirror mode (pannagram -rev): query_02 reversed the chromosome before
            # cutting it. Detect it on the first part and align the same sequence.
            beg = int(first_part[0].split('|')[3])
            part = first_part[1]
            if seq[beg - 1:beg - 1 + len(part)].upper() != part.upper():
                rev = seq[::-1]
                if rev[beg - 1:beg - 1 + len(part)].upper() == part.upper():
                    seq = rev
                    print('prep: %s chr %d is reversed (mirror mode)' % (acc, i_acc), file=sys.stderr)
                else:
                    sys.exit('prep: the parts of %s chr %d do not match the chromosome' % (acc, i_acc))
            write_record(fq, 'Q|%s|%d' % (acc, i_acc), seq)
            n_q += 1

    # ---- Reference ----
    n_r = 0
    with open(args.out_ref, 'w') as fr, open(args.out_names, 'w') as fn:
        for i_ref in sorted({t[2] for t in tasks}):
            recs = list(read_fasta_records(chrom_file(args.path_chrom, args.ref, i_ref)))
            if not recs or not recs[0][1]:
                continue
            write_record(fr, 'R|%d' % i_ref, recs[0][1])
            fn.write('R|%d\t%s\n' % (i_ref, recs[0][0]))
            n_r += 1

    print('prep: %d query and %d reference chromosomes' % (n_q, n_r), file=sys.stderr)


# ----------------------------------------------------------------------------
#  split
# ----------------------------------------------------------------------------

class Parts:
    """Parts of one query chromosome, sorted by start."""

    def __init__(self, path):
        names, beg, end = [], [], []
        if os.path.exists(path):
            for name, seq in read_fasta_records(path):
                b = int(name.split('|')[3])
                names.append(name); beg.append(b); end.append(b + len(seq) - 1)
        order = np.argsort(np.array(beg, dtype=np.int64), kind='stable')
        self.names = [names[i] for i in order]
        self.beg = np.array(beg, dtype=np.int64)[order]
        self.end = np.array(end, dtype=np.int64)[order]
        # running maximum of the ends: parts may differ in length (the last one)
        self.end_max = np.maximum.accumulate(self.end) if len(self.end) else self.end

    def overlapping(self, q1, q2):
        """Indexes of the parts that overlap [q1, q2]."""
        if not len(self.beg):
            return range(0)
        i_from = int(np.searchsorted(self.end_max, q1, side='left'))
        i_to = int(np.searchsorted(self.beg, q2, side='right'))
        return range(i_from, i_to)


def split(args):
    tasks = read_tasks(args.tasks)
    wanted = {(t[0], t[1], t[2]): t[3] for t in tasks}
    ref_names = {}
    with open(args.names) as f:
        for line in f:
            k, v = line.rstrip('\n').split('\t')
            ref_names[k] = v

    parts_cache = {}
    # (acc, i_acc, i_ref) -> part index -> [(score, row)]
    hits = defaultdict(lambda: defaultdict(list))
    n_aln = n_piece = 0

    for line in sys.stdin:
        if not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        qname, qs, qe, strand = f[0], int(f[2]), int(f[3]), f[4]
        tname, ts, te = f[5], int(f[7]), int(f[8])
        _, acc, i_acc = qname.split('|')
        i_acc = int(i_acc)
        i_ref = int(tname.split('|')[1])
        key = (acc, i_acc, i_ref)
        if key not in wanted:
            continue
        cs = next((t[5:] for t in f[12:] if t.startswith('cs:Z:')), None)
        if cs is None:
            sys.exit('paf_to_parts_ga: no cs tag; run FastGA with -pafS')
        n_aln += 1

        t_aln, q_aln = aln_from_cs(cs)
        t_aln = t_aln.upper(); q_aln = q_aln.upper()
        if strand == '-':
            # BLAST orientation: query forward, the reference reverse-complemented
            q_aln = revcomp(q_aln); t_aln = revcomp(t_aln)

        qa = np.frombuffer(q_aln.encode(), dtype=np.uint8)
        sa = np.frombuffer(t_aln.encode(), dtype=np.uint8)
        q_ok = qa != 45                      # '-'
        s_ok = sa != 45
        pair = q_ok & s_ok
        qpos = qs + np.cumsum(q_ok)          # 1-based query position of each column
        scnt = np.cumsum(s_ok)               # reference bases used up to the column
        ident_cum = np.cumsum(pair & (qa == sa))
        pair_cols = np.flatnonzero(pair)
        if not len(pair_cols):
            continue

        if key[:2] not in parts_cache:
            parts_cache[key[:2]] = Parts(parts_file(args.path_parts, acc, i_acc))
        parts = parts_cache[key[:2]]
        sname = ref_names.get(tname, tname)

        for ip in parts.overlapping(qs + 1, qe):
            pb, pe = parts.beg[ip], parts.end[ip]
            # first and last aligned pair of bases inside the part
            c0 = int(np.searchsorted(qpos, pb, side='left'))
            c1 = int(np.searchsorted(qpos, pe, side='right')) - 1
            k0 = int(np.searchsorted(pair_cols, c0, side='left'))
            k1 = int(np.searchsorted(pair_cols, c1, side='right')) - 1
            if k1 < k0:
                continue
            a, b = int(pair_cols[k0]), int(pair_cols[k1])
            length = b - a + 1
            if length < args.min_len:
                continue
            n_ident = int(ident_cum[b] - (ident_cum[a - 1] if a > 0 else 0))
            pident = 100.0 * n_ident / length
            if pident < args.p_ident:
                continue
            if strand == '+':
                s1 = ts + int(scnt[a]); s2 = ts + int(scnt[b])
            else:
                s1 = te - int(scnt[a]) + 1; s2 = te - int(scnt[b]) + 1
            row = (parts.names[ip], int(qpos[a] - pb + 1), int(qpos[b] - pb + 1), s1, s2,
                   pident, length, q_aln[a:b + 1], t_aln[a:b + 1], sname)
            hits[key][ip].append((2 * n_ident - length, row))
            n_piece += 1

    # ---- Write every requested table, also the empty ones ----
    n_rows = 0
    for key, out in wanted.items():
        with open(out, 'w') as fo:
            per_part = hits.get(key, {})
            for ip in sorted(per_part):
                rows = sorted(per_part[ip], key=lambda h: -h[0])
                if args.max_hsps > 0:
                    rows = rows[:args.max_hsps]
                for _, r in rows:
                    fo.write('%s\t%d\t%d\t%d\t%d\t%.3f\t%d\t%s\t%s\t%s\n' % r)
                    n_rows += 1

    print('split: %d alignments -> %d pieces -> %d rows in %d tables'
          % (n_aln, n_piece, n_rows, len(wanted)), file=sys.stderr)


# ----------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)

    pp = sub.add_parser('prep')
    pp.add_argument('--tasks', required=True)
    pp.add_argument('--path_chrom', required=True)
    pp.add_argument('--path_parts', required=True)
    pp.add_argument('--ref', required=True)
    pp.add_argument('--out_query', required=True)
    pp.add_argument('--out_ref', required=True)
    pp.add_argument('--out_names', required=True)

    ps = sub.add_parser('split')
    ps.add_argument('--tasks', required=True)
    ps.add_argument('--path_parts', required=True)
    ps.add_argument('--names', required=True)
    ps.add_argument('--p_ident', type=float, default=0)
    ps.add_argument('--max_hsps', type=int, default=1)
    ps.add_argument('--min_len', type=int, default=30, help='Minimum length of a piece inside a part')

    args = p.parse_args()
    prep(args) if args.cmd == 'prep' else split(args)


if __name__ == '__main__':
    main()
