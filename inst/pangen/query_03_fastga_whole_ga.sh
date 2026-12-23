#!/bin/bash
# FastGA without parts: every accession (whole genome) against the whole reference.
# The reference index is built once. Output: <acc>_<i_acc>_<i_ref>.txt with whole
# alignments in the BLAST format, for synteny_01_majoir_ga.R
# FastGA and GIXmake must be in PATH, or in the folder $FASTGA_BIN.
# ----------------------------------------------------------------------------
#            ERROR HANDLING BLOCK
# ----------------------------------------------------------------------------
INSTALLED_PATH=${PANNAGRAM_PATH:-$(Rscript -e "cat(system.file(package = 'pannagram'))")}
source $INSTALLED_PATH/utils/chunk_error_control.sh

# ----------------------------------------------------------------------------
#             FUNCTIONS
# ----------------------------------------------------------------------------

source $INSTALLED_PATH/utils/utils_bash.sh

print_usage() {
  echo "-path_chrom"
  echo "-path_result"
  echo "-ref"
  echo "-p_ident"
  echo "-cores"
  echo "-min_len      FastGA -l, minimum alignment length (default 100)"
  echo "-split_chr    T: every query chromosome against the reference in parallel (default F)"
  echo "-path_log"
  echo "-combinations"
  echo "-accessions"
}

# ----------------------------------------------------------------------------
#                 PARAMETERS
# ----------------------------------------------------------------------------

while [ $# -gt 0 ]
do
    case $1 in
    -path_chrom) path_chrom=$2; shift 2;;
    -path_parts) shift 2;;   # not used
    -path_result) path_blast=$2; shift 2;;
    -ref) ref_name=$2; shift 2;;
    -p_ident) p_ident=$2; shift 2;;
    -cores) cores=$2; shift 2;;
    -min_len) min_len=$2; shift 2;;
    -split_chr) split_chr=$2; shift 2;;
    -word_size) shift 2;;   # BLAST-only
    -path_log) path_log=$2; shift 2;;
    -combinations) file_combinations=$2; shift 2;;
    -accessions) file_accessions=$2; shift 2;;
    *) print_usage
       echo "$0: error - unrecognized option $1" 1>&2; exit 1;;
    esac
done

cores="${cores:-30}"
p_ident="${p_ident:-85}"
min_len="${min_len:-100}"
split_chr="${split_chr:-F}"

# FastGA and GIXmake exit with an error for more than 32 threads
FASTGA_MAX_T=32
cores_ga=$(( cores < FASTGA_MAX_T ? cores : FASTGA_MAX_T ))

# FastGA and GIXmake sometimes crash (segmentation fault, a race between their threads),
# and the same command works the next time: several attempts, without core dumps
n_try=3
ulimit -S -c 0

if [ -n "${FASTGA_BIN}" ]; then
    export PATH="${FASTGA_BIN%/}:${PATH}"
fi
for tool in FastGA GIXmake; do
    if ! command -v "$tool" > /dev/null 2>&1; then
        echo "$tool is not found: add FastGA to PATH or set FASTGA_BIN" 1>&2
        exit 1
    fi
done

# FastGA -i >= 0.8 fails with short -l; the real p_ident filter is in paf_to_pairs_ga.py
fga_ident=$(awk -v p="$p_ident" 'BEGIN { if (p > 70) p = 70; printf "%.2f", p / 100 }')
pairs_ga="$INSTALLED_PATH/pangen/paf_to_pairs_ga.py"

mkdir -p "$path_blast"
path_ga="${path_blast}ga/"
mkdir -p "$path_ga"

# ----------------------------------------------------------------------------
#                 TASKS: one line per output table
# ----------------------------------------------------------------------------

file_tasks="${path_ga}tasks.tsv"
> "$file_tasks"

accessions=()
while IFS= read -r accession; do
    if [[ "$accession" != "$ref_name" ]]; then
        accessions+=("$accession")
    fi
done < "${file_accessions}"

ref_count=$(ls "${path_chrom}" | grep "^${ref_name}_chr[0-9][0-9]*\.fasta$" | wc -l)

for acc_name in "${accessions[@]}"; do
    if [ ! -s "${file_combinations}" ]; then
        # All-to-all
        count=$(ls "${path_chrom}" | grep "^${acc_name}_chr[0-9][0-9]*\.fasta$" | wc -l)
        for ((i_acc=1; i_acc<=count; i_acc++)); do
            for ((i_ref=1; i_ref<=ref_count; i_ref++)); do
                printf '%s\t%s\t%s\t%s\n' "$acc_name" "$i_acc" "$i_ref" \
                    "${path_blast}${acc_name}_${i_acc}_${i_ref}.txt" >> "$file_tasks"
            done
        done
    else
        # Only combinations from file_combinations
        while IFS=$'\t' read -r i_acc i_ref || [ -n "$i_acc" ]; do
            printf '%s\t%s\t%s\t%s\n' "$acc_name" "$i_acc" "$i_ref" \
                "${path_blast}${acc_name}_${i_acc}_${i_ref}.txt" >> "$file_tasks"
        done < "${file_combinations}"
    fi
done

# ----------------------------------------------------------------------------
#                 REFERENCE INDEX: once
# ----------------------------------------------------------------------------

file_ref="${path_ga}reference.fasta"
file_names="${path_ga}reference_names.tsv"
file_log_ref="${path_log}fastga_${ref_name}.log"

tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/fastga_whole.XXXXXX")
trap 'rm -rf "${tmp_dir}"' EXIT

if [ ! -f "${path_ga}reference.gix" ]; then
    echo "New attempt:" > "$file_log_ref"
    [ "$cores_ga" -lt "$cores" ] && echo "FastGA threads: ${cores_ga} (of ${cores} cores)" >> "$file_log_ref"
    python3 "$pairs_ga" ref --tasks "$file_tasks" --path_chrom "$path_chrom" --ref "$ref_name" \
            --out "$file_ref" --names "$file_names" >> "$file_log_ref" 2>&1
    for ((i_try=1; i_try<=n_try; i_try++)); do
        GIXmake -T"${cores_ga}" -P"${tmp_dir}" "$file_ref" "${path_ga}reference" >> "$file_log_ref" 2>&1 && break
        echo "GIXmake has failed, attempt ${i_try} of ${n_try}" >> "$file_log_ref"
        rm -f "${path_ga}".reference.* "${path_ga}reference.1gdb" "${path_ga}reference.gix"
    done 2>> "$file_log_ref"
    if [ ! -f "${path_ga}reference.gix" ]; then
        echo "GIXmake has failed, see ${file_log_ref}" 1>&2
        exit 1
    fi
fi

# ----------------------------------------------------------------------------
#                 FASTGA: one accession at a time, all cores
# ----------------------------------------------------------------------------

for acc_name in "${accessions[@]}"; do

    file_log="${path_log}fastga_${acc_name}.log"

    # Done before: nothing to do
    if [ -f "$file_log" ] && grep -qx "Done\." "$file_log"; then
        echo "Over." >> "$file_log"
        continue
    fi
    echo "New attempt:" > "$file_log"
    [ "$cores_ga" -lt "$cores" ] && echo "FastGA threads: ${cores_ga} (of ${cores} cores)" >> "$file_log"

    file_query="${path_ga}query_${acc_name}.fasta"
    python3 "$pairs_ga" query --tasks "$file_tasks" --path_chrom "$path_chrom" --acc "$acc_name" \
            --out "$file_query" >> "$file_log" 2>&1

    if grep -q '^>' "$file_query"; then
        set +e
        set -o pipefail
        for ((i_try=1; i_try<=n_try; i_try++)); do
            # Index of the query from a crashed attempt
            rm -f "${path_ga}".query_"${acc_name}".* "${path_ga}"query_"${acc_name}".1gdb "${path_ga}"query_"${acc_name}".gix
            if [ "$split_chr" == "T" ]; then
                # one FastGA per query chromosome, all of them at once
                path_split="${path_ga}split_${acc_name}/"
                mkdir -p "$path_split"
                awk -v d="$path_split" '/^>/ { n++; f = d "chr" n ".fasta" } { print > f }' "$file_query"
                n_chr=$(ls "$path_split" | wc -l)
                n_threads=$(( cores / n_chr > 0 ? cores / n_chr : 1 ))
                (( n_threads > FASTGA_MAX_T )) && n_threads=$FASTGA_MAX_T
                ls "${path_split}"chr*.fasta \
                  | parallel --will-cite -j "$n_chr" \
                        "FastGA -T${n_threads} -P${tmp_dir} -pafS -i${fga_ident} -l${min_len} {} ${path_ga}reference.gix > {.}.paf" \
                        2>> "$file_log"
                status_fga=$?
                cat "${path_split}"*.paf \
                  | python3 "$pairs_ga" pairs --tasks "$file_tasks" --names "$file_names" --acc "$acc_name" \
                            --p_ident "$p_ident" --min_len "$min_len" --threads "$cores" >> "$file_log" 2>&1
                status=$?
                [ $status_fga -eq 0 ] || status=$status_fga
                rm -rf "$path_split"
            else
                FastGA -T"${cores_ga}" -P"${tmp_dir}" -pafS -i"${fga_ident}" -l"${min_len}" \
                       "$file_query" "${path_ga}reference.gix" 2>> "$file_log" \
                  | python3 "$pairs_ga" pairs --tasks "$file_tasks" --names "$file_names" --acc "$acc_name" \
                            --p_ident "$p_ident" --min_len "$min_len" --threads "$cores" >> "$file_log" 2>&1
                status=$?
            fi
            [ $status -eq 0 ] && break
            echo "FastGA has failed, attempt ${i_try} of ${n_try}" >> "$file_log"
        done 2>> "$file_log"
        set +o pipefail
        set -e
        if [ $status -ne 0 ]; then
            echo "FastGA has failed, see ${file_log}" 1>&2
            exit 1
        fi
    else
        awk -F'\t' -v a="$acc_name" '$1 == a { print $4 }' "$file_tasks" | while IFS= read -r f; do > "$f"; done
    fi

    # FastGA keeps the query index next to the fasta
    rm -f "$file_query" "${path_ga}".query_"${acc_name}".* "${path_ga}"query_"${acc_name}".1gdb "${path_ga}"query_"${acc_name}".gix

    echo "Done." >> "$file_log"
done

# Clean up
rm -rf "$path_ga"
