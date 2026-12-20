#!/usr/bin/env bash
# Exercise the launcher's checkpoint logic and the installed stages 16 and 17.
# Optional arguments: original second-round FASTA, legacy alignment, new width.
set -eu
launcher=${LAUNCHER:-$(dirname "$0")/../inst/pannagram_n.sh}
INSTALLED_PATH=$(Rscript -e 'cat(find.package("pannagram"))')
source "$INSTALLED_PATH/utils/utils_bash.sh"
with_level() { :; }
pokaz_error() { echo "$*" >&2; }
root=$(mktemp -d)
trap 'rm -rf "$root"' EXIT
path_log=$root/log/
path_inter_synteny=$root/syn/
path_inter_msa=$root/msa/
second=$root/syn/large_1_1_second
aln=$root/syn/large_1_1_aln
combined=$root/syn/large_1_1
mkdir -p "$path_log" "$path_inter_msa" "$second" "$aln" "$combined"
input=$second/locus_1.fasta
output=$aln/locus_1_aligned.fasta
if (( $# )); then
    cp "$1" "$input"
    cp "$2" "$output"
    width=$3
else
    flank=$(printf 'A%.0s' {1..30})
    for id in a b; do
        printf '>%s\n%sACGTACGTACGT%s\n' "$id" "$flank" "$flank" >> "$input"
        printf '>%s\nACGTACGTACGT\n' "$id" >> "$output"
    done
    width=12
fi
while read -r name; do
    echo x > "$path_inter_msa$name"
    echo "$path_inter_msa$name" >> "${path_inter_msa}loci_large_1_1.txt"
    awk -v id=">$name" '/^>/ {emit=($0==id); next} emit {print}' "$output" > "$combined/$name.txt"
done < <(sed -n 's/^>//p' "$output")
sed -n '/^migrate_legacy_step_markers /,/^# Check start and end/p' "$launcher" > "$root/check"
sed -n '/^# ---- Additional MAFFT ----/,/^# ---- Combine all together ----/p' "$launcher" > "$root/stages"
test -s "$root/stages"
nchr=1 cores=1 log_level=2 one_step=F
run() (
    step_start=$1 step_end=$2 clean=$3
    source "$root/check"
    step_num=16
    source "$root/stages"
)
echo 15 > "${path_log}comb_07_long_done"
echo 16 > "${path_log}comb_08_mafft2_done"
echo 17 > "${path_log}comb_09_combine_done"
echo 18 > "${path_log}comb_10_final_done"
mkdir "${path_log}comb_09_combine"
echo Done > "${path_log}comb_09_combine/chr_1_large.log"
cp "$output" "$root/original"
reject() {
    local expected=$1 status
    shift
    set +e
    ( set -e; run "$@" ) > "$root/rejected" 2>&1
    status=$?
    set -e
    test "$status" -ne 0
    grep -q -- "$expected" "$root/rejected"
    cmp "$root/original" "$output"
}
reject '-s 16 -cleanup' 0 100 F
test -f "${path_log}comb_09_combine_done"
# A chromosome ledger alone can also cause stale reuse.
rm "${path_log}comb_09_combine_done" "${path_log}comb_10_final_done"
reject '-s 16 -cleanup' 0 100 F
echo 17 > "${path_log}comb_09_combine_done"
echo 18 > "${path_log}comb_10_final_done"
mv "$second" "$second.saved"
reject 'Missing intermediate' 16 100 T
mv "$second.saved" "$second"
# Reproduce the mixed state left by an earlier single installation.
echo 16 > "${path_log}comb_08_mafft2_single_done"
reject '-s 16 -cleanup' 0 100 F
run 16 16 T
test ! -e "${path_log}comb_09_combine_done"
test ! -e "${path_log}comb_10_final_done"
test -f "${path_log}comb_10_final_done.single-reset"
run 0 100 F
test -f "${path_log}comb_09_combine_done"
test ! -e "${path_log}comb_09_combine_done.single-reset"
for result in "$combined"/*.txt; do
    test "$(wc -L < "$result")" -eq "$width"
done
test "$(sed -n '2p' "$output" | wc -L)" -eq "$width"
stat -c '%y' "$output" "$combined"/*.txt > "$root/before"
run 0 100 F
stat -c '%y' "$output" "$combined"/*.txt | cmp "$root/before" -
echo "PASS migration and resume, width $width"
