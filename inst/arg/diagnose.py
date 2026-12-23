"""Experimental ARG diagnostics for a single aligned FASTA region."""
import argparse
from itertools import groupby
from pathlib import Path

DNA = set("ACGT")


def read_msa(path):
    records = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"Duplicate ID {name}")
            records[name] = []
        elif line.strip():
            if not records:
                raise ValueError("Expected FASTA")
            records[name].append(line.strip().upper())
    seqs = ["".join(parts) for parts in records.values()]
    if len(seqs) < 2 or not seqs[0] or len(set(map(len, seqs))) != 1:
        raise ValueError("Expected at least two aligned, nonempty sequences")
    for seq in seqs:
        if set(seq) - set("ACGT-NRYKMSWBDHV"):
            raise ValueError("Invalid nucleotide")
    return list(records), seqs


def training(col):
    return len(set(col)) == 2 and set(col) <= DNA


def prepare(names, seqs, prefix):
    if len(names) % 2:
        raise ValueError("Phased diploid export requires an even haplotype count")
    pairs = [f"pair{i}" for i in range(len(names)//2)]
    with open(prefix + ".samples", "x") as out:
        print(*names, sep="\n", file=out)
    with open(prefix + ".vcf", "x") as out:
        print("##fileformat=VCFv4.2", file=out)
        print(f"##contig=<ID=1,length={len(seqs[0])}>", file=out)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=out)
        print("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".replace(" ", "\t"),
              *pairs, sep="\t", file=out)
        for pos, col in enumerate(zip(*seqs), 1):
            if training(col):
                ref, alt = sorted(set(col))
                bits = ["01"[int(x == alt)] for x in col]
                gt = ["|".join(bits[i:i+2]) for i in range(0, len(bits), 2)]
                print(1, pos, ".", ref, alt, ".", "PASS", ".", "GT", *gt,
                      sep="\t", file=out)


def presence(col):
    return "".join("1" if x in DNA else "0" if x == "-" else "?" for x in col)


def events(seqs):
    # A run describes an observed pattern, not necessarily a single mutation.
    for pattern, group in groupby(enumerate(zip(*seqs)), lambda item: presence(item[1])):
        start = None
        for i, col in group:
            if start is None:
                start = i
            if not training(col) and len(set(col) & DNA) > 1:
                yield i, i+1, "base", "".join(x if x in DNA else "?" for x in col)
        if "0" in pattern and "1" in pattern:
            yield start, i+1, "presence", pattern


def score(ts, seqs, origin):
    if ts.num_samples != len(seqs):
        raise ValueError("Sample count mismatch")
    for start, end, kind, pattern in events(seqs):
        alleles = sorted(set(pattern) - {"?"})
        genotypes = [-1 if x == "?" else alleles.index(x) for x in pattern]
        left = start + origin
        while left < end + origin:
            tree = ts.at(left)
            right = min(tree.interval.right, end + origin)
            steps = excess = "NA"
            if tree.num_roots == 1:
                _, mutations = tree.map_mutations(genotypes, alleles)
                steps = len(mutations)
                excess = steps - (len(alleles) - 1)
            yield (start, end, kind, pattern, left-origin, right-origin, steps, excess)
            left = right


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("msa")
    prep.add_argument("prefix")
    check = sub.add_parser("score")
    check.add_argument("msa")
    check.add_argument("samples", help="IDs in tree sequence sample order")
    check.add_argument("trees", nargs="+")
    check.add_argument("--origin", type=float, required=True,
                       help="Tree coordinate corresponding to the first MSA base")
    args = parser.parse_args()
    names, seqs = read_msa(args.msa)
    if args.action == "prepare":
        prepare(names, seqs, args.prefix)
        return
    import tskit
    order = Path(args.samples).read_text().splitlines()
    if sorted(order) != sorted(names):
        parser.error("Sample IDs mismatch")
    lookup = dict(zip(names, seqs))
    seqs = [lookup[name] for name in order]
    print("draw", "start", "end", "kind", "pattern", "part_start", "part_end",
          "steps", "excess", sep="\t")
    for path in args.trees:
        for row in score(tskit.load(path), seqs, args.origin):
            print(path, *row, sep="\t")


if __name__ == "__main__":
    main()
