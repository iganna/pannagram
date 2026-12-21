#!/usr/bin/env bash
# Exercise the launcher's checkpoint logic around comb_07_msa_heuristics (step 15)
# and comb_09 (step 16): migration of a MAFFT project, a bounded migration,
# resume after an interruption, and that MAFFT is not called.
set -eu
launcher=${LAUNCHER:-$(dirname "$0")/../inst/pannagram_n.sh}
INSTALLED_PATH=${INSTALLED_PATH:-$(Rscript -e 'cat(find.package("pannagram"))')}
source "$INSTALLED_PATH/utils/utils_bash.sh"
with_level() { :; }
pokaz_error() { echo "$*" >&2; }
root=$(mktemp -d)
trap 'rm -rf "$root"' EXIT

# No MAFFT: a fake one that records any call
mkdir -p "$root/bin"
printf '#!/bin/sh\necho called >> %s/mafft_called\nexit 1\n' "$root" > "$root/bin/mafft"
chmod +x "$root/bin/mafft"
PATH="$root/bin:$PATH"

path_log=$root/log/
path_inter_synteny=$root/syn/
path_inter_msa=$root/msa/
heur=$root/syn/large_1_1_heur
combined=$root/syn/large_1_1
mkdir -p "$path_log" "$path_inter_msa" "$path_inter_synteny"

# Three genomes, four loci: aligned, empty, one sequence, duplicates
fa=$(printf 'A%.0s' {1..30})
ft=$(printf 'T%.0s' {1..30})
printf '%s\n' "${fa}ACGTACGTTTGACCAGTAGG${ft}" "" "${fa}GGATCC${ft}" "${fa}ACGTACGT${ft}" > "$path_inter_synteny/g1_large_1_1.txt"
printf '%s\n' "${fa}ACGTACGTTTGACCATAGG${ft}"  "" ""                   "${fa}ACGTACGT${ft}" > "$path_inter_synteny/g2_large_1_1.txt"
printf '%s\n' "${fa}ACGTTTGACCAGTAGGCC${ft}"   "" ""                   "${fa}ACGGT${ft}"    > "$path_inter_synteny/g3_large_1_1.txt"
ls "$path_inter_synteny"*large_1_1.txt > "${path_inter_msa}loci_large_1_1.txt"

sed -n '/^migrate_legacy_step_markers /,/^# Check start and end/p' "$launcher" > "$root/check"
sed -n '/^# Align LONG sequences\./,/^# ---- Combine all together ----/p' "$launcher" > "$root/stages"
test -s "$root/check"
test -s "$root/stages"
grep -q comb_07_msa_heuristics "$root/stages"
nchr=1 cores=2 log_level=0 one_step=F
run() (
    step_start=$1 step_end=$2 clean=$3
    source "$root/check"
    step_num=15
    source "$root/stages"
)
reject() {
    local expected=$1 status
    shift
    set +e
    ( set -e; run "$@" ) > "$root/rejected" 2>&1
    status=$?
    set -e
    test "$status" -ne 0
    grep -q -- "$expected" "$root/rejected"
}

# ---- A project aligned by MAFFT ----
echo 14 > "${path_log}comb_06_short_done"
echo 15 > "${path_log}comb_07_long_done"
echo 16 > "${path_log}comb_08_mafft2_done"
echo 17 > "${path_log}comb_09_combine_done"
echo 18 > "${path_log}comb_10_final_done"
mkdir "${path_log}comb_09_combine"
echo Done > "${path_log}comb_09_combine/chr_1_large.log"

reject '-s 15 -cleanup' 0 100 F
reject '-s 15 -cleanup' 15 100 F
reject '-s 15 -cleanup' 16 100 T
test -f "${path_log}comb_09_combine_done"
# A chromosome ledger alone can also cause stale reuse.
rm "${path_log}comb_09_combine_done" "${path_log}comb_10_final_done"
reject '-s 15 -cleanup' 0 100 F
echo 17 > "${path_log}comb_09_combine_done"
echo 18 > "${path_log}comb_10_final_done"
mv "$path_inter_synteny/g2_large_1_1.txt" "$root/g2.saved"
reject 'Missing sequences' 15 100 T
mv "$root/g2.saved" "$path_inter_synteny/g2_large_1_1.txt"

# ---- Bounded migration: only the new step ----
run 15 15 T
test -f "${path_log}comb_07_msa_heuristics_done"
test ! -e "${path_log}comb_07_long_done"
test ! -e "${path_log}comb_08_mafft2_done"
test ! -e "${path_log}comb_09_combine_done"
test -f "${path_log}comb_09_combine_done.heur-reset"
test -f "${path_log}comb_10_final_done.heur-reset"
test "$(ls "$heur" | wc -l)" -eq 4
test ! -s "$heur/locus_2.fasta"

# ---- The rest: comb_09 consumes its reset flag ----
run 0 100 F
test -f "${path_log}comb_09_combine_done"
test ! -e "${path_log}comb_09_combine_done.heur-reset"
width=$(sed -n '2p' "$heur/locus_1.fasta" | wc -L)
for g in g1 g2 g3; do
    test "$(sed -n '1p' "$combined/${g}_large_1_1.txt.txt" | wc -L)" -eq "$width"
done

# ---- Nothing is redone ----
stat -c '%y' "$heur"/* "$combined"/* > "$root/before"
run 0 100 F
stat -c '%y' "$heur"/* "$combined"/* | cmp "$root/before" -

# ---- Interrupted inside a chromosome: only the missing locus is aligned ----
cp "$heur/locus_1.fasta" "$root/locus_1.fasta"
rm -f "${path_log}comb_07_msa_heuristics_done" "$heur/locus_1.fasta"
sed -i '/^Done$/d' "${path_log}comb_07_msa_heuristics/chr_1_large.log"
stat -c '%y' "$heur/locus_3.fasta" > "$root/before"
run 15 15 F
cmp "$root/locus_1.fasta" "$heur/locus_1.fasta"
stat -c '%y' "$heur/locus_3.fasta" | cmp "$root/before" -

test ! -e "$root/mafft_called"
echo "PASS migration and resume, width $width"
