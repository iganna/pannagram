#!/bin/bash
# Fast bash replacement for query_01_to_chr.R (STEP 1: genomes -> chromosomes).
# For each accession it streams the genome FASTA with awk and writes
# the first <n.chr> sequences as <path.out>/<acc>_chr<i>.fasta (header
# ">${acc}_Chr<i>", sequence on ONE line) plus a length table
# <path.out>/<acc>_chr_len.txt with columns "acc chr len name".
#
# Behaviour is kept the same as in the R version:
#  - CR of CRLF line endings is removed, sequences are upper-cased;
#  - spaces and tabs in the names become '_';
#  - empty file, no headers or an empty sequence are errors, nothing is written;
#  - a genome with fewer sequences than --n.chr is skipped, unless --f.chr.anal T;
#  - a missing genome file is reported and skipped;
#
# Accepts the same options as query_01_to_chr.R (extra ones are ignored).
set -uo pipefail

path_in=""; path_out=""; cores=1; nchr=0; file_acc=""; f_chr_anal="F"
while [ $# -gt 0 ]; do
  case "$1" in
    --path.in)       path_in="$2";       shift 2;;
    --path.out)      path_out="$2";       shift 2;;
    --cores)         cores="$2";          shift 2;;
    --n.chr)         nchr="$2";           shift 2;;
    --accessions)    file_acc="$2";       shift 2;;
    --path.log)      shift 2;;            # accepted, not needed here
    --log.level)     shift 2;;
    --f.chr.anal)    f_chr_anal="$2";    shift 2;;
    *)               shift;;
  esac
done

# ensure trailing slash on the directories
[ "${path_in: -1}" = "/" ]  || path_in="${path_in}/"
[ "${path_out: -1}" = "/" ] || path_out="${path_out}/"
mkdir -p "$path_out"

# Split one accession's genome into per-chromosome files + length table.
split_one() {
  local acc="$1" path_in="$2" path_out="$3" nchr="$4" f_chr_anal="$5"
  local genome="" ext
  for ext in fasta fna fa fas; do
    if [ -f "${path_in}${acc}.${ext}" ]; then genome="${path_in}${acc}.${ext}"; break; fi
  done
  if [ -z "$genome" ]; then echo "query_01_to_chr: genome for '${acc}' not found in ${path_in}" >&2; return 0; fi

  # Pass 1: check the file the way readFasta does and count the sequences; nothing is written
  local total
  total=$(awk '
    { sub(/\r$/, "") }
    /^>/ { n++; next }
    { if (n >= 1) cnt[n] += length($0) }
    END {
      if (NR == 0) { print "empty file" > "/dev/stderr"; exit 3 }
      if (n == 0)  { print "no headers" > "/dev/stderr"; exit 3 }
      for (i = 1; i <= n; i++) if (cnt[i] == 0) { print "empty sequence for header " i > "/dev/stderr"; exit 3 }
      print n
    }' "$genome") || { echo "query_01_to_chr: broken FASTA for '${acc}': ${genome}" >&2; return 1; }

  local n="$nchr"; [ "$n" = "0" ] && n="$total"
  if [ "$total" -lt "$n" ]; then
    echo "query_01_to_chr: accession '${acc}' was not analysed, not enough chromosomes in the genome. Exist: ${total} Required: ${n}" >&2
    case "$f_chr_anal" in T|TRUE|true|True) n="$total";; *) return 0;; esac
  fi

  # Pass 2: write the chromosomes and the length table
  awk -v acc="$acc" -v nchr="$n" -v outdir="$path_out" -v lenfile="${path_out}${acc}_chr_len.txt" '
  { sub(/\r$/, "") }
  /^>/ {
    if (prevout != "") { printf "\n" > prevout; close(prevout); prevout="" }
    idx++
    if (idx <= nchr) {
      name = substr($0, 2); gsub(/[ \t]/, "_", name)
      names[idx] = name; len[idx] = 0
      cur = sprintf("%s%s_chr%d.fasta", outdir, acc, idx)
      printf ">%s_Chr%d\n", acc, idx > cur
      prevout = cur
    }
    next
  }
  { if (idx >= 1 && idx <= nchr) { s = toupper($0); printf "%s", s > cur; len[idx] += length(s) } }
  END {
    if (prevout != "") printf "\n" > prevout
    print "acc\tchr\tlen\tname" > lenfile
    for (i = 1; i <= nchr; i++) printf "%s\t%d\t%d\t%s\n", acc, i, len[i], names[i] >> lenfile
  }
  ' "$genome"
}
export -f split_one

# One accession per task, in parallel across cores.
if command -v parallel >/dev/null 2>&1; then
  grep -v '^[[:space:]]*$' "$file_acc" | parallel --will-cite -j "$cores" split_one {} "$path_in" "$path_out" "$nchr" "$f_chr_anal"
else
  rc=0
  while IFS= read -r acc || [ -n "$acc" ]; do
    [ -n "$acc" ] || continue
    split_one "$acc" "$path_in" "$path_out" "$nchr" "$f_chr_anal" || rc=1
  done < "$file_acc"
  exit "$rc"
fi
