#!/bin/bash

INSTALLED_PATH=${PANNAGRAM_PATH:-$(Rscript -e "cat(system.file(package = 'pannagram'))")}

if [ -z "$INSTALLED_PATH" ]; then
    echo "Error: package 'pannagram' is not installed."
    exit 1
fi

# Hand over to a private copy of this file, so that editing or reinstalling it
# cannot corrupt a run that is already in flight. Guarded, because bin/* is a
# symlink into the working tree while the helpers come from the installed
# package: right after a `git pull` this script can be newer than they are.
if [ -f "$INSTALLED_PATH/utils/chunk_pin_self.sh" ]; then
    source "$INSTALLED_PATH/utils/chunk_pin_self.sh"
fi

FASTA_SUFFIX=("fa" "fasta" "fas" "fna" "fn" "ffn" "faa")

source "$INSTALLED_PATH/utils/chunk_error_control.sh"
source "$INSTALLED_PATH/utils/utils_bash.sh"
source "$INSTALLED_PATH/utils/help_simsearch.sh"
source "$INSTALLED_PATH/utils/argparse_simsearch.sh"

# ----------------------------------------------------------------------------
#            MAIN
# ----------------------------------------------------------------------------

output_pref=$(add_symbol_if_missing "$output_pref" "/")
# pokaz_message "Prefex for the output file was changed to ${output_pref}"

# Create intermediate directory
intermediate_dir="${output_pref}.intermediate"
mkdir -p "$intermediate_dir"
# pokaz_message "Intermediate files will be stored in $intermediate_dir"


# Add all FASTA files from path_genome to db_files if path_genome is not empty
if [ ! -z "$path_genome" ]; then

    path_genome=$(add_symbol_if_missing "$path_genome" "/")
    db_files=()

    for ext in "${FASTA_SUFFIX[@]}"; do
        for genome_file in "$path_genome"/*.$ext; do
            if [ -e "$genome_file" ]; then
                db_file=$(basename "$genome_file")
                db_files+=("$db_file")
            fi
        done
    done
fi

# Add file_seq to db_files if it's not empty
if [ ! -z "$file_seq" ]; then
    path_genome="$(dirname "$file_seq")/"
    db_files=("$(basename "$file_seq")")
fi

# Add file_genome to db_files if it's not empty
if [ ! -z "$file_genome" ]; then
    path_genome="$(dirname "$file_genome")/"
    db_files=("$(basename "$file_genome")")
fi

# ---------------------------------------------
# Outputs are named by the part of the file name before the first dot, so two
# targets like a.1.fasta and a.2.fasta would overwrite each other's results
declare -A db_pref_seen
for db_file in "${db_files[@]}"; do
    db_pref=${db_file%%.*}
    if [[ "$db_pref" == *,* ]]; then
        pokaz_error "Error: the name of ${db_file} contains a comma. Rename it."
        exit 1
    fi
    if [ -n "${db_pref_seen[$db_pref]+x}" ]; then
        pokaz_error "Error: ${db_pref_seen[$db_pref]} and ${db_file} share the output prefix '${db_pref}'. Rename one of them."
        exit 1
    fi
    db_pref_seen[$db_pref]="$db_file"
done

# Checksum of the query: a result is reused only for the same query
query_sum=$(cksum < "$file_input")

# A search on a set of sequences and on a genome give different outputs and
# BLAST results, so the mode is a part of every stamp
if [ -n "$file_seq" ]; then
    search_mode="seq"
else
    search_mode="genome"
fi
blast_params="mode=${search_mode} aa=${use_aa} word=${word_size:-20} dust=${SIMSEARCH_DUST:-no}"

# Version of the cache: results of other versions are not trusted and are recomputed.
# Increase it when the stamps or the meaning of the cached files change.
cache_version=2

# The BLAST results are needed after this run: kept explicitly or for a later -afterblast
if [ "$keep_blast_flag" -eq 1 ] || [ "$stop_after_blast_flag" -eq 1 ]; then
    blast_kept=1
else
    blast_kept=0
fi

# A stamp is published as a whole: an interrupted write leaves no stamp
stamp_write() {
    printf '%s\n' "$2" > "${1}.part" && mv -f "${1}.part" "$1"
}

# Sizes of files, to notice damaged or changed ones
file_sizes() {
    local f
    for f in "$@"; do
        printf '%s ' "$(wc -c < "$f" | tr -d ' ')"
    done
}

# Identity floor of BLAST itself (-perc_identity of the nucleotide search on sequences):
# hits below it are not in the BLAST results, so these results can serve only
# a search with the same or a higher similarity
if [ "$search_mode" == "seq" ] && [ "$use_aa" -ne 1 ]; then
    identity_min=$((similarity - 1))
else
    identity_min=0
fi

# Checksums of the targets, computed once
declare -A target_sums
for db_file in "${db_files[@]}"; do
    target_sums[$db_file]=$(cksum < "${path_genome}${db_file}")
done

# Names of the files of a target and everything its results depend on:
# query, target content and search parameters.
# The target is identified by its content: the same path and size do not
# guarantee the same sequences.
target_setup() {
    db_file="$1"
    db_pref=${db_file%%.*}
    db_name="${db_pref}"
    file_out_pref="${output_pref}${db_pref}_${similarity}_${coverage}"
    file_out_cnt="${file_out_pref}.cnt"
    file_out_stamp="${file_out_pref}.stamp"
    db_file_full="${path_genome}${db_file}"
    db_path_intermediate="${intermediate_dir}/${db_name}"
    blast_res="${intermediate_dir}/${db_name}.blast.tmp"
    target_stamp="target ${target_sums[$db_file]}"
    blast_stamp="cache ${cache_version}
query ${query_sum}
${target_stamp}
blast ${blast_params}"
    run_stamp="${blast_stamp}
params gap=${gap_factor:-1} gapabs=${gap_abs:-20000}"
}

# Why the BLAST results of the current target cannot be used (empty if they can)
blast_problem() {
    if [ ! -f "$blast_res" ]; then
        echo "the file is not found"
        return
    fi
    if [ ! -f "${blast_res}.stamp" ]; then
        echo "its origin is unknown (made by an older version or by an interrupted run)"
        return
    fi
    if [ "$(grep -v '^identity.min \|^size ' "${blast_res}.stamp")" != "$blast_stamp" ]; then
        echo "it was obtained for another query, target or BLAST parameters, or by another version"
        return
    fi
    if [ "$(sed -n 's/^size //p' "${blast_res}.stamp")" != "$(file_sizes "$blast_res")" ]; then
        echo "its size differs from the recorded one (the file is damaged or was changed)"
        return
    fi
    local id_min=$(sed -n 's/^identity.min //p' "${blast_res}.stamp")
    if [ -z "$id_min" ] && [ "$identity_min" -ne 0 ]; then
        echo "its identity floor is unknown"
        return
    fi
    if [ "${id_min:-0}" -gt "$identity_min" ]; then
        echo "it has only the hits with identity >= ${id_min}%, the similarity ${similarity}% needs >= ${identity_min}%"
        return
    fi
}

# Only a genome search keeps its results between runs, and only when all of them are there.
# (The .rds of a search on sequences does not depend on the thresholds in its name.)
# The stamp holds the sizes of the results: damaged or changed ones are recomputed.
# With -keepblast or -stopafterblast the BLAST results must be there too.
results_ready() {
    [ "$search_mode" == "genome" ] && \
    [ -f "$file_out_cnt" ] && [ -f "${file_out_pref}.table" ] && [ -f "${file_out_pref}.gff" ] && \
    [ -f "$file_out_stamp" ] && \
    [ "$(grep -v '^size ' "$file_out_stamp")" == "$run_stamp" ] && \
    [ "$(sed -n 's/^size //p' "$file_out_stamp")" == "$(file_sizes "$file_out_cnt" "${file_out_pref}.table" "${file_out_pref}.gff")" ] && \
    { [ "$blast_kept" -ne 1 ] || [ -z "$(blast_problem)" ]; }
}

# BLAST results are reused only for the same query, target and BLAST parameters.
# All the targets are checked before anything is changed: a refused run changes nothing.
if [ "$after_blast_flag" -eq 1 ]; then
    for db_file in "${db_files[@]}"; do
        target_setup "$db_file"
        if results_ready; then
            continue
        fi
        problem=$(blast_problem)
        if [ -n "$problem" ]; then
            pokaz_error "Error: ${blast_res} cannot be used: ${problem}. Rerun without -afterblast."
            exit 1
        fi
    done
fi

# ---------------------------------------------
# Run the pipeline

for db_file in "${db_files[@]}"; do
    target_setup "$db_file"

    if results_ready; then
       pokaz_message "Counts for ${db_pref} have been estimated."
       continue
    fi

    # Results of another query, target or parameters must not survive this run.
    # Only the outputs of the current mode: the other mode has its own files.
    # (With -afterblast the BLAST results of all the targets are already checked.)
    if [ "$search_mode" == "genome" ]; then
        if [ -f "$file_out_cnt" ]; then
            pokaz_attention "Old counts for ${db_pref} are removed: they may belong to another query, target or parameters, or be incomplete."
        fi
        rm -f "${file_out_pref}.cnt" "${file_out_pref}.table" "${file_out_pref}.gff" "$file_out_stamp"
    else
        rm -f "${output_pref}${db_name}.rds" "${file_out_pref}.txt"
    fi

    # Create DB in intermediate_dir
    # A kept database is reused only for the same target file
    db_stamp="${db_path_intermediate}.target"
    if [ ! -f "$db_stamp" ] || [ "$(cat "$db_stamp")" != "$target_stamp" ]; then
        rm -f "${db_path_intermediate}".[np]?? "$db_stamp"
    fi
    if [ ! -f "${db_path_intermediate}.phr" ] && [ ! -f "${db_path_intermediate}.nhr" ]; then
        pokaz_stage "Creating database for $db_file..."
        makeblastdb -in "$db_file_full" -dbtype "$dbtype" -out "$db_path_intermediate" > /dev/null
        stamp_write "$db_stamp" "$target_stamp"
    fi

    # Use the existing BLAST results (checked before the loop) or run BLAST
    if [ "$after_blast_flag" -ne 1 ]; then
        rm -f "${blast_res}.stamp"
        # Perform BLAST search
        pokaz_stage "BLAST search $(basename "$file_input") in $(basename "$db_file")"
        pokaz_message "Running BLAST on ${cores} threads..."
        if [ "$use_aa" -eq 1 ]; then
            blast_res_pre="${blast_res}.pre"

            $blast_cmd \
                -db "$db_path_intermediate" \
                -query "$file_input" \
                -out "$blast_res_pre" \
                -outfmt "6 qseqid qstart qend sstart send pident length sseqid qlen slen" \
                -num_threads "$cores"
            
            # Remove previous file with aa reults
            rm -f "$blast_res"

            Rscript "$INSTALLED_PATH/sim/sim_modify_blast_results.R" \
                --file.init "$blast_res_pre" \
                --file.mod "$blast_res"
        else
            # Nucleotide search. For a genome search, report mismatch/gaps (so the
            # similarity is measured on substitutions only), seed more densely, and
            # skip the identity floor -- similarity and coverage are enforced per
            # assembled copy in sim_in_genome.R. The sequence-set search keeps the
            # identity floor and the default seeding.
            if [ -n "$file_seq" ]; then
                blast_outfmt="6 qseqid qstart qend sstart send pident length sseqid qlen slen"
                blast_extra=( -perc_identity "$((similarity - 1))" )
            else
                blast_outfmt="6 qseqid qstart qend sstart send pident length sseqid qlen slen mismatch gaps"
                # -word_size drives sensitivity: the default 20 (megablast) is fast
                # and fine for near-identical copies, but under-aligns divergent /
                # cross-species copies. A smaller word (<=15) needs the blastn task.
                if [ "${word_size:-20}" -le 15 ]; then
                    blast_task="blastn"
                else
                    blast_task="megablast"
                fi
                # -dust: masking of low-complexity QUERY stretches. Off by default,
                # which is what TE detection wants in principle -- but with it off a
                # representative carrying even a 60-bp (AT)n tail seeds across a whole
                # repeat-rich genome: measured 114 M HSPs on a 2.8 Gb frog and 470 M on
                # the 32 Gb axolotl, 99.5 % of them under 100 bp. blastn soft-masks by
                # default, so `yes` removes the SEEDS in those stretches only and lets
                # extension run through them: a diverged copy of the element body is
                # unaffected. Set SIMSEARCH_DUST=yes to switch it on. (Env var rather
                # than a CLI flag because argparse_simsearch.sh is read from the
                # INSTALLED package copy, so a new flag would need a reinstall.)
                blast_extra=( -task "$blast_task" -word_size "${word_size:-20}" -evalue 1e-5 -dust "${SIMSEARCH_DUST:-no}" )
            fi
            $blast_cmd \
                -db "$db_path_intermediate" \
                -query "$file_input" \
                -out "$blast_res" \
                -outfmt "$blast_outfmt" \
                "${blast_extra[@]}" \
                -num_threads "$cores"
        fi
        # Written last, with the size of the results: an interrupted run leaves no stamp
        stamp_write "${blast_res}.stamp" "${blast_stamp}
identity.min ${identity_min}
size $(file_sizes "$blast_res")"
    fi

    # Check if the BLAST results file is empty
    if [ ! -s "${blast_res}" ]; then
        pokaz_message "Blast result is empty for ${db_file}"
        if [ "$blast_kept" -ne 1 ] && [ "$after_blast_flag" -ne 1 ]; then
            rm -f "$blast_res" "${blast_res}.stamp" "$blast_res_pre" "${db_path_intermediate}".*
        fi
        continue
    fi

    # BLAST only: the next target
    if [ "$stop_after_blast_flag" -eq 1 ]; then
        continue
    fi

    # ---------------------------------------------
    # Proceed to similarity search
    pokaz_stage "Processing BLAST-results..."

    # Determine if the search is on a set of sequences or a genome
    if [ -n "$file_seq" ]; then
        # On a set of sequences
        Rscript "$INSTALLED_PATH/sim/sim_in_seqs.R" \
            --in_file "$file_input" \
            --res "$blast_res" \
            --out "${output_pref}${db_name}.rds" \
            --sim "$similarity" \
            --use_strand "$use_strand" \
            --db_file "$db_file_full" \
            --coverage "${coverage}" \
            --positions "$use_positions"
    else
        # On a genome
        Rscript "$INSTALLED_PATH/sim/sim_in_genome.R" \
            --in_file "$file_input" \
            --res "$blast_res" \
            --out "${output_pref}${db_name}" \
            --sim "$similarity" \
            --coverage "$coverage" \
            --gap "${gap_factor:-1}" \
            --gapabs "${gap_abs:-20000}"

        # Written last: an interrupted run leaves no stamp and is redone
        if [ -f "$file_out_cnt" ] && [ -f "${file_out_pref}.table" ] && [ -f "${file_out_pref}.gff" ]; then
            stamp_write "$file_out_stamp" "${run_stamp}
size $(file_sizes "$file_out_cnt" "${file_out_pref}.table" "${file_out_pref}.gff")"
        fi

        # pokaz_message "File with counts was generated: ${file_out_cnt}"
    fi

    # Remove the BLAST results and database if not needed
    if [ "$blast_kept" -ne 1 ] && [ "$after_blast_flag" -ne 1 ]; then
        rm -f "$blast_res" "${blast_res}.stamp"
        rm -f "$blast_res_pre"
        rm -f "${db_path_intermediate}".*
    fi

done

if [ "$stop_after_blast_flag" -eq 1 ]; then
    pokaz_message "Simsearch was stopped after BLAST, but before the output files were created."
    exit 0
fi

# Remove the intermediate directory; rmdir keeps it if another run still uses it
if [ "$blast_kept" -ne 1 ] && [ "$after_blast_flag" -ne 1 ]; then
    rmdir "$intermediate_dir" 2>/dev/null || true
fi

# Combine the files of the targets of THIS run to the total count file;
# other .cnt files in the folder (e.g. of genomes removed since) are not used
if [[ -z "$file_seq" && -z "$file_genome" ]]; then
    targets=""
    for db_file in "${db_files[@]}"; do
        targets="${targets}${targets:+,}${db_file%%.*}"
    done
    Rscript "$INSTALLED_PATH/sim/sim_in_genome_combine.R" \
        --out_dir "$output_pref" \
        --targets "$targets" \
        --sim "$similarity" \
        --coverage "$coverage"
fi

pokaz_message "Done!"