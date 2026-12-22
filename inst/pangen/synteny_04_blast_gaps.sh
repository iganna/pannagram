#!/bin/bash
INSTALLED_PATH=$(Rscript -e "cat(system.file(package = 'pannagram'))")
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
}

# ----------------------------------------------------------------------------
#                 PARAMETERS
# ----------------------------------------------------------------------------

while [ $# -gt 0 ]; do
    case $1 in
        -path_gaps) path_gaps=$2 ;shift 2;;
        -log_path) log_path=$2; shift 2;;
        -penalty) penalty=$2; shift 2;;
        -gapopen) gapopen=$2; shift 2;;
        -gapextend) gapextend=$2; shift 2;;
        -xdrop_gap) xdrop_gap=$2; shift 2;;
        -xdrop_gap_final) xdrop_gap_final=$2; shift 2;;
        -max_hsps) max_hsps=$2; shift 2;;
        -cores) cores=$2; shift 2;;
        -p_ident) p_ident=$2; shift 2;;
        -word_size) w_size=$2; shift 2;;
        *) 
            print_usage
            echo "$0: error - unrecognized option $1" 1>&2
            exit 1
            ;;
    esac
done

# echo  ${path_gaps}

penalty="${penalty:--2}"
gapopen="${gapopen:-10}"
gapextend="${gapextend:-2}"
# X-dropoff for gapped extension (same recipe as step 3): low values stop extension
# at divergent patches -> cleaner gap alignments + faster (early termination on repeats).
xdrop_gap="${xdrop_gap:-15}"
xdrop_gap_final="${xdrop_gap_final:-30}"
max_hsps="${max_hsps:-1}"
cores="${cores:-30}"
p_ident="${p_ident:-85}"
w_size="${w_size:-15}"  # gaps-blast word_size fallback (tuned 2026-07-10 to 15 = speed/coverage knee). Normally supplied by pannagram.sh as -word_size ${w_size_gap}; see the sweep table in pannagram.sh.


# Path to databases
path_db=${path_gaps}db/
if [ ! -d "${path_db}" ]; then
  mkdir -p "${path_db}"
fi

# ----------------------------------------------------------------------------
#                 FUNC: CREATE DATABASE
# ----------------------------------------------------------------------------

export path_gaps
export path_db
export log_path
export p_ident
export xdrop_gap
export xdrop_gap_final
export w_size   # used by process_blast_normal via GNU parallel -> must be exported

function process_db {
    query_file_path="$1"

    # Extract the file name from the full file path.
    query_file=$(basename "$query_file_path")
    # Replace 'query' with 'base' in the file name.
    base_file="${query_file/query/base}"


    # If log file exists and has the word "Done" - then don't run the blast again
    file_log="${log_path}${query_file}_db.log"
    if [ -f "$file_log" ]; then
        if grep -q "Done" "$file_log"; then
            echo "Over." >> "$file_log"
            return 0
        fi
    fi
    echo "New attempt:" > "$file_log"  # Create or empty the log file

    # Check if BLAST database files do not exist.
    if [ -f "${path_gaps}${base_file}" ] && [ ! -f "${base_file}.nhr" ] && [ ! -f "${base_file}.nin" ] && [ ! -f "${base_file}.nsq" ]; then
        # Create BLAST database
        makeblastdb -in ${path_gaps}${base_file} -dbtype nucl -out ${path_db}${base_file}  &> /dev/null

        if [ -d "$log_path" ]; then
            echo "Done." >> "$file_log"
        fi
    fi
}


# ----------------------------------------------------------------------------
#                 FUNC: RUN BLAST
# ----------------------------------------------------------------------------

function process_blast_normal {
    query_file_path="$1"

    query_file=$(basename "$query_file_path")
    base_file="${query_file/query/base}"
    # synteny_03 may split one unit's query into <unit>q<N>_query.fasta chunks (both normal
    # gap batches and the residual). Every chunk of a unit shares the ONE subject file
    # <unit>_base.fasta -- the chunk index belongs to the query side only.
    if [[ "$query_file" =~ q[0-9]+_query\.fasta$ ]]; then
        base_file=$(echo "$query_file" | sed -E 's/q[0-9]+_query\.fasta$/_base.fasta/')
    fi

    out_file="${query_file/query/out}"
    out_file="${out_file%.fasta}.txt"

    # ------------------------------------------
    # If log file exists and has the word "Done" - then don't run the blast again
    file_log="${log_path}${query_file}_normal.log"
    if [ -f "$file_log" ]; then
        if grep -q "Done" "$file_log"; then
            echo "Over." >> "$file_log"
            return 0
        fi
    fi
    
    echo "New attempt:" > "$file_log"  # Create or empty the log file

    # Execute BLAST search.
    # -subject (in-memory) instead of a pre-built -db: each gap batch is tiny (~batch.size.gaps
    # seqs) and used by exactly ONE blastn, so makeblastdb was pure per-invocation overhead
    # (~0.1s x ~1000 batches ~= 100s single-threaded). -subject yields BYTE-IDENTICAL hits.
    # process_db is no longer called (see MAIN); we only need the base+query fastas to exist.
    if [[ -e ${path_gaps}${base_file} ]] && \
       [[ -e ${path_gaps}${query_file} ]]; then

        if [[ -e "${path_gaps}${out_file}" ]]; then
            rm "${path_gaps}${out_file}"
        fi

        blastn -subject ${path_gaps}${base_file} \
               -query ${path_gaps}${query_file}  \
               -out ${path_gaps}${out_file} \
               -outfmt "6 qseqid qstart qend sstart send pident length qseq sseq sseqid" \
               -perc_identity "${p_ident}" \
               -xdrop_gap "${xdrop_gap}" -xdrop_gap_final "${xdrop_gap_final}" \
               -word_size "${w_size}" \
               -max_hsps 10  >> "$file_log" 2>&1 && status=0 || status=$?

        # A failed blastn must not leave "Done": the next run would skip this batch
        # as finished. The partial output is removed, the job (and the step) fails.
        if [ "$status" -ne 0 ]; then
            echo "blastn has failed with exit code ${status}" >> "$file_log"
            rm -f "${path_gaps}${out_file}"
            echo "synteny_04: blastn failed for ${query_file} (exit code ${status}), see ${file_log}" >&2
            return 1
        fi

        if [ -d "$log_path" ]; then
            echo "Done." >> "$file_log"
        fi

    fi
}


# BLAST search in "cross" mode
function process_blast_cross {
    query_file_path="$1"

    query_file=$(basename "$query_file_path")
    base_file="${query_file/query/base}"

    out_file="${query_file/query/out}"
    out_file="${out_file%.fasta}.txt"

    # ------------------------------------------
    # If log file exists and has the word "Done" - then don't run the blast again
    file_log="${log_path}${query_file}_cross.log"
    if [ -f "$file_log" ]; then
        if grep -q "Done" "$file_log"; then
            echo "Over." >> "$file_log"
            return 0
        fi
    fi

    echo "New attempt:" > "$file_log"  # Create or empty the log file

    if [[ $query_file != *residual* ]]; then
        base_file="${query_file/query/residual_base}"
        out_file="${query_file/query/out_on_residual}"
        out_file="${out_file%.fasta}.txt"
    else
        base_file="${query_file/residual_query/base}"
        out_file="${query_file/query/out_on_core}"
        out_file="${out_file%.fasta}.txt"
    fi

    if [[ -e ${path_db}${base_file}.nhr ]] && \
       [[ -e ${path_db}${base_file}.nin ]] && \
       [[ -e ${path_db}${base_file}.nsq ]] && \
       [[ -e ${path_gaps}${query_file} ]]; then

        if [[ -e "${path_gaps}${out_file}" ]]; then
            rm "${path_gaps}${out_file}"
        fi

        blastn -db ${path_db}${base_file} \
               -query ${path_gaps}${query_file}  \
               -out ${path_gaps}${out_file} \
               -outfmt "6 qseqid qstart qend sstart send pident length qseq sseq sseqid" \
               -perc_identity "${p_ident}" \
               -word_size "${w_size}" \
               -max_hsps 5 >> "$file_log" 2>&1
        if [ -d "$log_path" ]; then
            echo "Done." >> "$file_log"
        fi
    fi

}

export -f process_blast_normal
export -f process_blast_cross
export -f process_db

# ----------------------------------------------------------------------------
#                 MAIN
# ----------------------------------------------------------------------------

# files_acc=($(find ${path_gaps} -name '*query*.fasta'))

# parallel --will-cite -j ${cores} process_db ::: ${files_acc[@]}
# parallel --will-cite -j ${cores}  process_blast_normal ::: "${files_acc[@]}" 
# parallel --will-cite -j ${cores}  process_blast_cross ::: "${files_acc[@]}" 

# process_db (makeblastdb) DISABLED: process_blast_normal now uses blastn -subject on the
# base fasta directly, so no pre-built DB is needed. On 1 core this drops ~1000 makeblastdb
# processes (~0.1s each ~= 100s). Result is byte-identical (verified: same hits).
# find "${path_gaps}" -name '*query*.fasta' | parallel --will-cite -j "${cores}" process_db
#
# LARGEST FIRST. The tasks are wildly uneven (the biggest is routinely 100x the median), and
# a long task started last holds one core while every other core has already drained. Feeding
# parallel in descending input size is the classic LPT rule: it costs one stat() per file and
# bounds the makespan at (4/3 - 1/(3*cores)) of the optimum instead of leaving it hostage to
# whatever order find happened to return. perl (a GNU parallel dependency anyway) does the
# sort in one process, so it is portable and safe for any number of files, unlike `ls -S`
# behind xargs, which would silently sort each xargs chunk on its own.
find "${path_gaps}" -name '*query*.fasta' -print0 \
  | perl -0ne 'chomp; push @f, $_; END { print map { "$_\n" } sort { -s $b <=> -s $a } @f }' \
  | parallel --will-cite -j "${cores}" process_blast_normal
# process_blast_cross DISABLED: its outputs (out_on_residual / out_on_core) are never read
# by synteny_05 (nor anywhere else in the codebase) -> dead compute (~1/3 of step 7).
# find "${path_gaps}" -name '*query*.fasta' | parallel --will-cite -j "${cores}" process_blast_cross



# find ${path_gaps} -name '*query*.fasta' | parallel --will-cite -j ${cores} process_db {} $path_gaps $path_db ${log_path}
# find ${path_gaps} -name '*query*.fasta' | parallel --will-cite -j ${cores} process_blast_normal {} $path_gaps $path_db ${log_path} ${p_ident}
# find ${path_gaps} -name '*query*.fasta' | parallel --will-cite -j ${cores} process_blast_cross {} $path_gaps $path_db ${log_path} ${p_ident}


# pokaz_message "Done!"
