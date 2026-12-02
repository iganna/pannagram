#!/usr/bin/env python3
"""
FastGA without parts (query_03_fastga_whole_ga.sh).

Whole FastGA alignments go to the per-pair tables <acc>_<i_acc>_<i_ref>.txt in the
BLAST format of the parts step
    qseqid qstart qend sstart send pident length qseq sseq sseqid
qseqid is acc_<acc>|chr_<i>|aln_<k>|1, so the positions are already chromosome
positions. synteny_01_majoir_ga.R builds the skeleton from them.

  ref    reference chromosomes -> one fasta (R|<i>) + table of original names
  query  query chromosomes of one accession -> one fasta (Q|<acc>|<i>)
  pairs  FastGA -pafS from stdin -> per-pair tables

Tasks file (tab-separated): acc  i_acc  i_ref  out_file
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paf_to_parts_ga import read_fasta_records, write_record, read_tasks, chrom_file  # noqa: E402
from paf_to_blast_ga import aln_from_cs, revcomp  # noqa: E402


def prep_ref(args):
    tasks = read_tasks(args.tasks)
    n = 0
    with open(args.out, 'w') as fr, open(args.names, 'w') as fn:
        for i_ref in sorted({t[2] for t in tasks}):
            recs = list(read_fasta_records(chrom_file(args.path_chrom, args.ref, i_ref)))
            if not recs or not recs[0][1]:
                continue
            write_record(fr, 'R|%d' % i_ref, recs[0][1])
            fn.write('R|%d\t%s\n' % (i_ref, recs[0][0]))
            n += 1
    print('ref: %d chromosomes' % n, file=sys.stderr)


def prep_query(args):
    tasks = read_tasks(args.tasks)
    n = 0
    with open(args.out, 'w') as fq:
        for i_acc in sorted({t[1] for t in tasks if t[0] == args.acc}):
            f_chr = chrom_file(args.path_chrom, args.acc, i_acc)
            if not os.path.exists(f_chr):
                continue
            recs = list(read_fasta_records(f_chr))
            if not recs or not recs[0][1]:
                continue
            write_record(fq, 'Q|%s|%d' % (args.acc, i_acc), recs[0][1])
            n += 1
    print('query %s: %d chromosomes' % (args.acc, n), file=sys.stderr)


_conv = {}


def _conv_init(wanted_keys, ref_names, p_ident, min_len):
    _conv.update(wanted=wanted_keys, ref_names=ref_names, p_ident=p_ident, min_len=min_len)


def convert(line):
    """One PAF line -> (key, row without qseqid), or None."""
    if not line.strip():
        return None
    f = line.rstrip('\n').split('\t')
    qname, qs, qe, strand = f[0], int(f[2]), int(f[3]), f[4]
    tname, ts, te = f[5], int(f[7]), int(f[8])
    _, acc, i_acc = qname.split('|')
    key = (acc, int(i_acc), int(tname.split('|')[1]))
    if key not in _conv['wanted']:
        return None
    cs = next((t[5:] for t in f[12:] if t.startswith('cs:Z:')), None)
    if cs is None:
        raise ValueError('no cs tag; run FastGA with -pafS')

    t_aln, q_aln = aln_from_cs(cs)
    t_aln = t_aln.upper(); q_aln = q_aln.upper()
    length = len(q_aln)
    if length < _conv['min_len']:
        return (key, None)
    qa = np.frombuffer(q_aln.encode(), dtype=np.uint8)
    sa = np.frombuffer(t_aln.encode(), dtype=np.uint8)
    n_ident = int(np.count_nonzero((qa == sa) & (qa != 45)))
    pident = 100.0 * n_ident / length
    if pident < _conv['p_ident']:
        return (key, None)
    if strand == '+':
        s1, s2 = ts + 1, te
    else:
        # BLAST orientation: query forward, the reference reverse-complemented
        q_aln = revcomp(q_aln); t_aln = revcomp(t_aln)
        s1, s2 = te, ts + 1
    return (key, '%d\t%d\t%d\t%d\t%.3f\t%d\t%s\t%s\t%s\n' %
            (qs + 1, qe, s1, s2, pident, length, q_aln, t_aln, _conv['ref_names'].get(tname, tname)))


def pairs(args):
    tasks = read_tasks(args.tasks)
    wanted = {(t[0], t[1], t[2]): t[3] for t in tasks if args.acc is None or t[0] == args.acc}
    ref_names = {}
    with open(args.names) as f:
        for line in f:
            k, v = line.rstrip('\n').split('\t')
            ref_names[k] = v

    # every requested table exists, also the empty ones
    for out in wanted.values():
        open(out, 'w').close()

    init = (set(wanted), ref_names, args.p_ident, args.min_len)
    if args.threads > 1:
        import multiprocessing as mp
        pool = mp.Pool(args.threads, initializer=_conv_init, initargs=init)
        results = pool.imap(convert, sys.stdin, chunksize=16)
    else:
        _conv_init(*init)
        pool = None
        results = map(convert, sys.stdin)

    handles = {}
    n_aln = n_rows = 0
    for res in results:
        if res is None:
            continue
        n_aln += 1
        key, row = res
        if row is None:
            continue
        if key not in handles:
            if len(handles) >= 200:
                for h in handles.values():
                    h.close()
                handles = {}
            handles[key] = open(wanted[key], 'a')
        handles[key].write('acc_%s|chr_%d|aln_%d|1\t%s' % (key[0], key[1], n_aln, row))
        n_rows += 1

    if pool is not None:
        pool.close(); pool.join()
    for h in handles.values():
        h.close()
    print('pairs: %d alignments -> %d rows in %d tables' % (n_aln, n_rows, len(wanted)), file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)

    pr = sub.add_parser('ref')
    pr.add_argument('--tasks', required=True)
    pr.add_argument('--path_chrom', required=True)
    pr.add_argument('--ref', required=True)
    pr.add_argument('--out', required=True)
    pr.add_argument('--names', required=True)

    pq = sub.add_parser('query')
    pq.add_argument('--tasks', required=True)
    pq.add_argument('--path_chrom', required=True)
    pq.add_argument('--acc', required=True)
    pq.add_argument('--out', required=True)

    pp = sub.add_parser('pairs')
    pp.add_argument('--tasks', required=True)
    pp.add_argument('--names', required=True)
    pp.add_argument('--acc', default=None)
    pp.add_argument('--p_ident', type=float, default=0)
    pp.add_argument('--min_len', type=int, default=0)
    pp.add_argument('--threads', type=int, default=1)

    args = p.parse_args()
    {'ref': prep_ref, 'query': prep_query, 'pairs': pairs}[args.cmd](args)


if __name__ == '__main__':
    main()
