#!/bin/bash
# FastGA version of synteny_04_blast_gaps.sh: every *query*.fasta of the gaps
# folder on its *base*.fasta. Same arguments and the same output files
# (*out*.txt, BLAST outfmt
#   6 qseqid qstart qend sstart send pident length qseq sseq sseqid),
# so synteny_05 reads them unchanged.
#
# FastGA reports a CIGAR/cs tag instead of the aligned sequences: it is run with
# -pafS (long cs string, every base spelled out) and paf_to_blast_ga.py rebuilds
# qseq/sseq, turns the 0-based PAF coordinates into the 1-based BLAST ones
# (sstart > send on the minus strand) and emulates -perc_identity and -max_hsps.
#
# FastGA, FAtoGDB and GIXmake must be in PATH, or in the folder $FASTGA_BIN.
INSTALLED_PATH=${PANNAGRAM_PATH:-$(Rscript -e "cat(system.file(package = 'pannagram'))")}
# ----------------------------------------------------------------------------
#            ERROR HANDLING BLOCK
# ----------------------------------------------------------------------------

source $INSTALLED_PATH/utils/chunk_error_control.sh

# ----------------------------------------------------------------------------
#             FUNCTIONS
# ----------------------------------------------------------------------------

source $INSTALLED_PATH/utils/utils_bash.sh

print_usage() {
  echo "-path_gaps"
  echo "-log_path"
  echo "-p_ident"
  echo "-cores"
  echo "-max_hsps"
  echo "-min_len      FastGA -l, minimum alignment length"
  echo "-word_size    accepted for compatibility with the BLAST version, ignored"
}

# ----------------------------------------------------------------------------
#                 PARAMETERS
# ----------------------------------------------------------------------------

while [ $# -gt 0 ]; do
    case $1 in
        -path_gaps) path_gaps=$2 ;shift 2;;
        -log_path) log_path=$2; shift 2;;
        -max_hsps) max_hsps=$2; shift 2;;
        -min_len) min_len=$2; shift 2;;
        -cores) cores=$2; shift 2;;
        -p_ident) p_ident=$2; shift 2;;
        -word_size) shift 2;;   # BLAST-only
        *)
            print_usage
            echo "$0: error - unrecognized option $1" 1>&2
            exit 1
            ;;
    esac
done

max_hsps="${max_hsps:-10}"   # as -max_hsps 10 in the BLAST version
cores="${cores:-30}"
p_ident="${p_ident:-85}"
min_len="${min_len:-50}"     # gaps are short; BLAST (word 15) finds shorter hits than FastGA's default 100

if [ -n "${FASTGA_BIN}" ]; then
    export PATH="${FASTGA_BIN%/}:${PATH}"
fi
for tool in FastGA FAtoGDB GIXmake; do
    if ! command -v "$tool" > /dev/null 2>&1; then
        echo "$tool is not found: add FastGA to PATH or set FASTGA_BIN" 1>&2
        exit 1
    fi
done

# FastGA's own identity cut-off stays lenient (at most 0.7): with -i >= 0.8 and a
# short -l (e.g. 50) FastGA fails ("Cannot write overlap gather file"). The real
# -p_ident filter is applied by paf_to_blast_ga.py.
fga_ident=$(awk -v p="$p_ident" 'BEGIN { if (p > 70) p = 70; printf "%.2f", p / 100 }')
paf2blast="$INSTALLED_PATH/pangen/paf_to_blast_ga.py"

export path_gaps log_path p_ident max_hsps min_len fga_ident paf2blast

# ----------------------------------------------------------------------------
#                 FUNC: RUN FASTGA
# ----------------------------------------------------------------------------

function process_fastga_normal {
    query_file_path="$1"

    query_file=$(basename "$query_file_path")
    base_file="${query_file/query/base}"
    # synteny_03 may split one unit's query into <unit>q<N>_query.fasta chunks; every
    # chunk of a unit shares the ONE subject file <unit>_base.fasta.
    if [[ "$query_file" =~ q[0-9]+_query\.fasta$ ]]; then
        base_file=$(echo "$query_file" | sed -E 's/q[0-9]+_query\.fasta$/_base.fasta/')
    fi

    out_file="${query_file/query/out}"
    out_file="${out_file%.fasta}.txt"

    # If log file exists and has the word "Done" - then don't run the search again
    file_log="${log_path}${query_file}_normal.log"
    if [ -f "$file_log" ]; then
        if grep -q "Done" "$file_log"; then
            echo "Over." >> "$file_log"
            return 0
        fi
    fi

    echo "New attempt:" > "$file_log"

    if [[ -e ${path_gaps}${base_file} ]] && \
       [[ -e ${path_gaps}${query_file} ]]; then

        rm -f "${path_gaps}${out_file}"

        # Nothing to align: empty result, as BLAST would write
        if ! grep -q '^>' "${path_gaps}${query_file}" || ! grep -q '^>' "${path_gaps}${base_file}"; then
            > "${path_gaps}${out_file}"
            echo "Done." >> "$file_log"
            return 0
        fi

        # FastGA writes its index next to the fasta, and chunks q<N> share one base file:
        # private copies in a temporary folder. Records of only N (FAtoGDB fails) are dropped.
        tmp_dir=$(mktemp -d "${TMPDIR:-/tmp}/fastga_gaps.XXXXXX")
        for f in "$query_file" "$base_file"; do
            awk '/^>/ { if (h != "" && s ~ /[ACGTacgt]/) print h "\n" s; h = $0; s = ""; next }
                 { s = s $0 }
                 END { if (h != "" && s ~ /[ACGTacgt]/) print h "\n" s }' \
                "${path_gaps}${f}" > "${tmp_dir}/${f}"
        done
        if ! grep -q '^>' "${tmp_dir}/${query_file}" || ! grep -q '^>' "${tmp_dir}/${base_file}"; then
            > "${path_gaps}${out_file}"
            rm -rf "${tmp_dir}"
            echo "Done." >> "$file_log"
            return 0
        fi
        # FastGA sometimes fails on a short -l ("Cannot write overlap gather file"):
        # then again with a longer one. The first length is tried twice: FastGA can also crash
        # by chance (a race between its threads), it is not a reason to change the length
        status=1
        for l_try in "${min_len}" "${min_len}" 60 100; do
            FastGA -T1 -P"${tmp_dir}" -pafS -i"${fga_ident}" -l"${l_try}" \
                   "${tmp_dir}/${query_file}" "${tmp_dir}/${base_file}" \
                   > "${tmp_dir}/out.paf" 2> "${tmp_dir}/err.txt"
            status=$?
            grep -v "Completed" "${tmp_dir}/err.txt" >> "$file_log"
            if [ $status -eq 0 ] && ! grep -q "Cannot write overlap" "${tmp_dir}/err.txt"; then
                break
            fi
            status=1
            echo "FastGA -l${l_try} has failed" >> "$file_log"
        done
        if [ $status -eq 0 ]; then
            python3 "${paf2blast}" --paf "${tmp_dir}/out.paf" --out "${path_gaps}${out_file}" \
                    --query "${path_gaps}${query_file}" \
                    --p_ident "${p_ident}" --max_hsps "${max_hsps}" >> "$file_log" 2>&1
            status=$?
        fi
        rm -rf "${tmp_dir}"
        [ $status -eq 0 ] || return 1

        if [ -d "$log_path" ]; then
            echo "Done." >> "$file_log"
        fi
    fi
}

export -f process_fastga_normal

# ----------------------------------------------------------------------------
#                 MAIN
# ----------------------------------------------------------------------------

# Largest first (LPT), as in the BLAST version
find "${path_gaps}" -name '*query*.fasta' -print0 \
  | perl -0ne 'chomp; push @f, $_; END { print map { "$_\n" } sort { -s $b <=> -s $a } @f }' \
  | parallel --will-cite -j "${cores}" process_fastga_normal
