#!/usr/bin/env python3
"""
Convert FastGA PAF output into the BLAST tabular format that pannagram reads:

    qseqid qstart qend sstart send pident length qseq sseq sseqid

FastGA does not print the aligned sequences, only a CIGAR (-pafx/-pafm) or a
cs tag (-pafs/-pafS). A CIGAR alone would need both genomes to rebuild qseq and
sseq, so FastGA is run with -pafS: the long cs string spells every base of the
alignment, and both aligned strings are rebuilt from it without any fasta:

    =ACGT   identical bases          -> both strings
    *xy     substitution, x on the target, y on the query
    +acg    bases in the query only  -> gap in the target string
    -acg    bases in the target only -> gap in the query string

A CIGAR is accepted as well (cg:Z: with =/X/I/D, or M), but then the query and
the target fasta are required (--query, --target) to fetch the bases.

Coordinates follow BLAST: 1-based and inclusive, the query is always on the plus
strand, and a minus-strand hit has sstart > send with sseq reverse-complemented.
PAF keeps the target forward and reverse-complements the query instead, so for a
minus hit both aligned strings are reverse-complemented here.

BLAST options that FastGA lacks are emulated:
    --p_ident    drop hits below this identity (blastn -perc_identity)
    --max_hsps   keep at most N best hits per query-subject pair (blastn -max_hsps)
Hits of one query come out together, queries in the order of the query fasta
(as BLAST writes them), and within a query the best hit first: synteny_01 takes
the first row of every query as its major hit.
"""

import argparse
import re
import sys
from collections import defaultdict

COMP = str.maketrans('ACGTNacgtn-', 'TGCANtgcan-')


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path, names=None):
    """Sequences of a fasta, keyed by the first word of the header."""
    seqs = {}
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None and (names is None or name in names):
                    seqs[name] = ''.join(chunks)
                name = line[1:].split()[0] if line[1:].strip() else ''
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None and (names is None or name in names):
        seqs[name] = ''.join(chunks)
    return seqs


def fasta_order(path):
    """Rank of every sequence in a fasta, by the first word of the header."""
    order = {}
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                name = line[1:].split()[0] if line[1:].strip() else ''
                if name not in order:
                    order[name] = len(order)
    return order


CS_RE = re.compile(r'(=[A-Za-z]+|\*[A-Za-z][A-Za-z]|\+[A-Za-z]+|-[A-Za-z]+|:[0-9]+|~[a-z]{2}[0-9]+[a-z]{2})')


def aln_from_cs(cs):
    """Aligned target and query strings from a long cs string (target orientation)."""
    t, q = [], []
    for op in CS_RE.findall(cs):
        c, body = op[0], op[1:]
        if c == '=':
            t.append(body); q.append(body)
        elif c == '*':
            t.append(body[0]); q.append(body[1])
        elif c == '+':
            t.append('-' * len(body)); q.append(body)
        elif c == '-':
            t.append(body); q.append('-' * len(body))
        else:
            raise ValueError('short-form or spliced cs is not supported (run FastGA with -pafS): ' + op)
    return ''.join(t), ''.join(q)


CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')


def aln_from_cigar(cigar, t_sub, q_sub):
    """Aligned target and query strings from a CIGAR and the two aligned substrings
    (target forward, query already in the target orientation)."""
    t, q = [], []
    it = iq = 0
    for n, op in CIGAR_RE.findall(cigar):
        n = int(n)
        if op in 'M=X':
            t.append(t_sub[it:it + n]); q.append(q_sub[iq:iq + n]); it += n; iq += n
        elif op == 'I':
            t.append('-' * n); q.append(q_sub[iq:iq + n]); iq += n
        elif op in 'DN':
            t.append(t_sub[it:it + n]); q.append('-' * n); it += n
        # S, H, P: nothing to align
    return ''.join(t), ''.join(q)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--paf', required=True, help='FastGA PAF (-pafS, or a CIGAR with --query/--target); - for stdin')
    p.add_argument('--out', required=True, help='Output in the BLAST outfmt 6 qseqid qstart qend sstart send pident length qseq sseq sseqid')
    p.add_argument('--query', default=None, help='Query fasta: the order of the output, and the bases if only a CIGAR is given')
    p.add_argument('--target', default=None, help='Target fasta: the bases if only a CIGAR is given')
    p.add_argument('--p_ident', type=float, default=0, help='Minimum identity, percent')
    p.add_argument('--max_hsps', type=int, default=0, help='Maximum hits per query-subject pair, 0 = all')
    args = p.parse_args()

    q_order = fasta_order(args.query) if args.query else {}
    q_seqs = t_seqs = None

    fin = sys.stdin if args.paf == '-' else open(args.paf)
    hits = defaultdict(list)       # query -> [(score, row)]
    first_seen = {}
    for line in fin:
        if not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        qname, qlen, qs, qe, strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        tname, tlen, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
        nmatch = int(f[9])
        tags = {t[:2]: t[5:] for t in f[12:]}

        if 'cs' in tags:
            t_aln, q_aln = aln_from_cs(tags['cs'])
        elif 'cg' in tags:
            if q_seqs is None:
                if not (args.query and args.target):
                    sys.exit('paf_to_blast_ga: a CIGAR needs --query and --target fasta')
                q_seqs = read_fasta(args.query)
                t_seqs = read_fasta(args.target)
            q_sub = q_seqs[qname][qs:qe]
            if strand == '-':
                q_sub = revcomp(q_sub)
            t_aln, q_aln = aln_from_cigar(tags['cg'], t_seqs[tname][ts:te], q_sub)
        else:
            sys.exit('paf_to_blast_ga: no cs or cg tag; run FastGA with -pafS')

        t_aln = t_aln.upper(); q_aln = q_aln.upper()
        aln_len = len(t_aln)
        n_ident = sum(a == b for a, b in zip(t_aln, q_aln) if a != '-')
        pident = 100.0 * n_ident / aln_len if aln_len else 0
        if pident < args.p_ident:
            continue

        if strand == '+':
            row = (qname, qs + 1, qe, ts + 1, te, pident, aln_len, q_aln, t_aln, tname)
        else:
            row = (qname, qs + 1, qe, te, ts + 1, pident, aln_len, revcomp(q_aln), revcomp(t_aln), tname)

        # BLAST-like score: matches minus mismatches minus gap columns
        score = 2 * n_ident - aln_len
        hits[qname].append((score, nmatch, row))
        if qname not in first_seen:
            first_seen[qname] = len(first_seen)
    if fin is not sys.stdin:
        fin.close()

    n_big = len(q_order)
    queries = sorted(hits, key=lambda q: q_order.get(q, n_big + first_seen[q]))
    with open(args.out, 'w') as out:
        for q in queries:
            rows = sorted(hits[q], key=lambda h: (-h[0], -h[1]))
            if args.max_hsps > 0:
                per_pair = defaultdict(int)
                kept = []
                for h in rows:
                    key = h[2][9]
                    if per_pair[key] < args.max_hsps:
                        per_pair[key] += 1
                        kept.append(h)
                rows = kept
            for _, _, r in rows:
                out.write('%s\t%d\t%d\t%d\t%d\t%.3f\t%d\t%s\t%s\t%s\n' % r)


if __name__ == '__main__':
    main()
