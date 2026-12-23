#!/usr/bin/env bash
# A change of -extra_aligner resets the extra stages from comb_12_extra1;
# pan and comb_11_extra1 stay, a rerun with the same value resets nothing.
set -eu
launcher=${LAUNCHER:-$(dirname "$0")/../inst/pannagram.sh}
INSTALLED_PATH=${INSTALLED_PATH:-$(Rscript -e 'cat(find.package("pannagram"))')}
source "$INSTALLED_PATH/utils/utils_bash.sh"
with_level() { :; }
pokaz_error() { echo "$*" >&2; }
pokaz_stage() { :; }
root=$(mktemp -d)
trap 'rm -rf "$root"' EXIT

path_log=$root/log/
path_inter_msa=$root/msa/
path_inter_synteny=$root/syn/
mkdir -p "$path_log" "$path_inter_msa" "$path_inter_synteny"
sed -n '/^file_params="\${path_log}command.log"/,/^# Check start and end/p' "$launcher" > "$root/check"
test -s "$root/check"
mode_pangen=msa name_mode_ref=ref name_mode_pre=pre name_mode_msa=msa
path_in=$root part_len=1000 purge_reps=T p_ident=85 p_ident_gap=85
nchr=1 one_step=F PANNAGRAM_ALIGNER= w_size=15 w_size_gap=15
acc_set=(g1 g2 g3) refs_all=(g1 g2)

run() (
    extra_aligner=$1 step_start=0 step_end=100 clean=F
    source "$root/check"
)

# A finished project made before the option: no prev_extra_aligner
n=0
for id in comb_06_short comb_07_msa_heuristics comb_09_combine comb_10_final comb_11_extra1 \
          comb_12_extra1 comb_13_extra1 comb_11_extra2 comb_12_extra2 comb_13_extra2; do
    n=$((n + 1)); echo $n > "${path_log}${id}_done"
done
mkdir -p "${path_log}comb_07_msa_heuristics"
cat > "${path_log}command.log" <<END
prev_mode_pangen=msa
prev_path_in=$root
prev_part_len=1000
prev_purge_reps=T
prev_p_ident=85
prev_p_ident_gap=85
prev_aligner=blast
END

run D > /dev/null
test -f "${path_log}comb_12_extra1_done"
grep -q '^prev_extra_aligner=D$' "${path_log}command.log"

run Dplus > /dev/null
grep -q '^prev_extra_aligner=Dplus$' "${path_log}command.log"
test -f "${path_log}comb_11_extra1_done"
test -f "${path_log}comb_10_final_done"
for id in comb_12_extra1 comb_13_extra1 comb_11_extra2 comb_12_extra2 comb_13_extra2; do
    test ! -e "${path_log}${id}_done"
    test -f "${path_log}${id}_done.heur-reset"
done
test ! -e "${path_log}comb_14_trans_extra2_done.heur-reset"

# The same value again: the pending resets stay, nothing new
rm "${path_log}comb_13_extra2_done.heur-reset"
run Dplus > /dev/null
test ! -e "${path_log}comb_13_extra2_done.heur-reset"
test -f "${path_log}comb_12_extra1_done.heur-reset"

# Back to D: the steps that ran again with Dplus are reset again
echo 25 > "${path_log}comb_12_extra1_done"
run D > /dev/null
test -f "${path_log}comb_12_extra1_done.heur-reset"
test ! -e "${path_log}comb_12_extra1_done"
echo "PASS extra aligner reset"
