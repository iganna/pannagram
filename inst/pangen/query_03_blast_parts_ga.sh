#!/bin/bash
# FastGA version of query_03_blast_parts.sh. Same arguments and the same output
# files (<acc>_<i_acc>_<i_ref>.txt, BLAST outfmt
#   6 qseqid qstart qend sstart send pident length qseq sseq sseqid),
# so synteny_01 reads them unchanged.
#
# Whole genome against whole genome, ONE FastGA call:
#   1. all query chromosomes and all reference chromosomes go into two fastas;
#   2. FastGA -pafS aligns them (one pass over the k-mer indexes, all cores);
#   3. paf_to_parts_ga.py cuts the long alignments back into the parts of
#      query_02 (the parts files define the parts: purged repeats are absent,
#      overlapping parts are allowed), keeps the best hit per part and reference
#      chromosome (-max_hsps) and writes the per-pair tables.
# Running FastGA per pair of chromosomes on the 1 kb parts instead was 10-20x
# slower than BLAST: the fixed cost of a call was paid for every pair.
#
# FastGA must be in PATH, or in the folder $FASTGA_BIN.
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
  echo "-path_parts"
  echo "-path_result"
  echo "-ref"
  echo "-p_ident"
  echo "-cores"
  echo "-max_hsps     best hits per part and reference chromosome (default 1)"
  echo "-min_len      FastGA -l, minimum length of a whole-genome alignment (default 100)"
  echo "-min_piece    minimum length of the piece of an alignment inside a part (default 30)"
  echo "-word_size    accepted for compatibility with the BLAST version, ignored"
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
    -path_parts) path_parts=$2; shift 2;;
    -path_result) path_blast=$2; shift 2;;
    -ref) ref_name=$2; shift 2;;
    -p_ident) p_ident=$2; shift 2;;
    -cores) cores=$2; shift 2;;
    -max_hsps) max_hsps=$2; shift 2;;
    -min_len) min_len=$2; shift 2;;
    -min_piece) min_piece=$2; shift 2;;
    -word_size) shift 2;;   # BLAST-only
    -path_log) path_log=$2; shift 2;;
    -combinations) file_combinations=$2; shift 2;;
    -accessions) file_accessions=$2; shift 2;;
    *) print_usage
       echo "$0: error - unrecognized option $1" 1>&2; exit 1;;
    esac
done

max_hsps="${max_hsps:-1}"
cores="${cores:-30}"
p_ident="${p_ident:-85}"
min_len="${min_len:-100}"
min_piece="${min_piece:-30}"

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
if ! command -v FastGA > /dev/null 2>&1; then
    echo "FastGA is not found: add FastGA to PATH or set FASTGA_BIN" 1>&2
    exit 1
fi

# FastGA's own identity cut-off stays lenient (at most 0.7): with -i >= 0.8 and a
# short -l FastGA fails ("Cannot write overlap gather file"). The real -p_ident
# filter is applied to every piece by paf_to_parts_ga.py.
fga_ident=$(awk -v p="$p_ident" 'BEGIN { if (p > 70) p = 70; printf "%.2f", p / 100 }')
parts_ga="$INSTALLED_PATH/pangen/paf_to_parts_ga.py"

mkdir -p "$path_blast"
path_ga="${path_blast}ga/"
mkdir -p "$path_ga"

file_log="${path_log}fastga_${ref_name}.log"

# Done before: nothing to do
if [ -f "$file_log" ] && grep -qx "Done\." "$file_log"; then
    echo "Over." >> "$file_log"
    exit 0
fi
echo "New attempt:" > "$file_log"
[ "$cores_ga" -lt "$cores" ] && echo "FastGA threads: ${cores_ga} (of ${cores} cores)" >> "$file_log"

# ----------------------------------------------------------------------------
#                 TASKS: one line per output table
# ----------------------------------------------------------------------------

file_tasks="${path_ga}tasks.tsv"
> "$file_tasks"

accessions=()
acc_counts=()
while IFS= read -r accession; do
    if [[ "$accession" != "$ref_name" ]]; then
        count=$(ls "${path_parts}" | grep "^${accession}_chr[0-9][0-9]*\.fasta$" | wc -l)
        accessions+=("$accession")
        acc_counts+=("$count")
    fi
done < "${file_accessions}"

ref_count=$(ls "${path_chrom}" | grep "^${ref_name}_chr[0-9][0-9]*\.fasta$" | wc -l)

if [ ! -s "${file_combinations}" ]; then
    # All-to-all
    for i in "${!accessions[@]}"; do
        acc_name="${accessions[$i]}"
        count="${acc_counts[$i]}"
        for ((i_acc=1; i_acc<=count; i_acc++)); do
            for ((i_ref=1; i_ref<=ref_count; i_ref++)); do
                printf '%s\t%s\t%s\t%s\n' "$acc_name" "$i_acc" "$i_ref" \
                    "${path_blast}${acc_name}_${i_acc}_${i_ref}.txt" >> "$file_tasks"
            done
        done
    done
else
    # Only combinations from file_combinations for all accessions
    while IFS= read -r acc_name; do
        if [[ "$acc_name" != "$ref_name" ]]; then
            while IFS=$'\t' read -r i_acc i_ref || [ -n "$i_acc" ]; do
                printf '%s\t%s\t%s\t%s\n' "$acc_name" "$i_acc" "$i_ref" \
                    "${path_blast}${acc_name}_${i_acc}_${i_ref}.txt" >> "$file_tasks"
            done < "${file_combinations}"
        fi
    done < "${file_accessions}"
fi

# ----------------------------------------------------------------------------
#                 GENOMES FOR FASTGA
# ----------------------------------------------------------------------------

file_query="${path_ga}query.fasta"
file_ref="${path_ga}reference.fasta"
file_names="${path_ga}reference_names.tsv"

python3 "$parts_ga" prep --tasks "$file_tasks" \
        --path_chrom "$path_chrom" --path_parts "$path_parts" --ref "$ref_name" \
        --out_query "$file_query" --out_ref "$file_ref" --out_names "$file_names" \
        >> "$file_log" 2>&1

# ----------------------------------------------------------------------------
#                 FASTGA + CUT INTO PARTS
# ----------------------------------------------------------------------------

if grep -q '^>' "$file_query" && grep -q '^>' "$file_ref"; then
    # FastGA keeps its indexes next to the fastas (in $path_ga) and its
    # temporary files in its own folder
    tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/fastga_parts.XXXXXX")
    set +e
    set -o pipefail
    for ((i_try=1; i_try<=n_try; i_try++)); do
        # Indexes from a crashed attempt
        rm -f "${path_ga}".query.* "${path_ga}".reference.* "${path_ga}"*.1gdb "${path_ga}"*.gix
        FastGA -T"${cores_ga}" -P"${tmp_dir}" -pafS -i"${fga_ident}" -l"${min_len}" \
               "$file_query" "$file_ref" 2>> "$file_log" \
          | python3 "$parts_ga" split --tasks "$file_tasks" --path_parts "$path_parts" \
                    --names "$file_names" --p_ident "$p_ident" --max_hsps "$max_hsps" \
                    --min_len "$min_piece" >> "$file_log" 2>&1
        status=$?
        [ $status -eq 0 ] && break
        echo "FastGA or the split has failed, attempt ${i_try} of ${n_try}" >> "$file_log"
    done 2>> "$file_log"
    set +o pipefail
    set -e
    rm -rf "${tmp_dir}"
    if [ $status -ne 0 ]; then
        echo "FastGA or the split has failed, see ${file_log}" 1>&2
        exit 1
    fi
else
    # nothing to align: empty tables
    cut -f4 "$file_tasks" | while IFS= read -r f; do > "$f"; done
fi

echo "Done." >> "$file_log"

# Clean up
rm -rf "$path_ga"
