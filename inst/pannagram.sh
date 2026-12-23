#!/bin/bash
#
# pannagram -- the alignment pipeline. The alignments are stored in
# the INTERVAL format: every /accs/<acc> dataset is an integer table
#     pan.beg | acc.beg | len | delta | block
# instead of a full vector along the pangenome coordinate (see
# utils/interval_func.R). The former pipeline with the vectors is in inst/old/classic.

INSTALLED_PATH=${PANNAGRAM_PATH:-$(Rscript -e "cat(system.file(package = 'pannagram'))")}

if [ -z "$INSTALLED_PATH" ]; then
    echo "Error: package 'pannagram' is not installed." >&2
    exit 1
fi

# Hand over to a private copy of this file, so that editing or reinstalling it
# cannot corrupt a run that is already in flight. Guarded, because bin/* is a
# symlink into the working tree while the helpers come from the installed
# package: right after a `git pull` this script can be newer than they are.
if [ -f "$INSTALLED_PATH/utils/chunk_pin_self.sh" ]; then
    source "$INSTALLED_PATH/utils/chunk_pin_self.sh"
fi

source $INSTALLED_PATH/utils/chunk_error_control.sh
source $INSTALLED_PATH/utils/utils_bash.sh
source $INSTALLED_PATH/utils/help_pannagram.sh
source $INSTALLED_PATH/utils/argparse_pannagram.sh
source $INSTALLED_PATH/utils/chunk_paths.sh

# Out-of-place synteny blocks (translocation suspects): written at synteny_01,
# read by comb_14_trans_check after the pangenome is built
path_suspect="${path_inter}suspect/"

# The launchers are symlinks into the working tree while the helpers above come
# from the installed package, so the two can get out of step.
if ! declare -F set_step_paths > /dev/null; then
    echo "Error: the installed pannagram package is older than this script." >&2
    echo "       Re-run ./user.sh -quick (or ./user.sh) from the repository root." >&2
    exit 1
fi

# Make folders
mkdir -p "${path_project}"
check_dir "${path_project}"

mkdir -p "${path_inter}"
mkdir -p ${path_log}

# LOGS
log_level=${log_level:-1}  # Set the default value to 'steps'

if ! [[ "$log_level" =~ ^[0-3]$ ]]; then
    pokaz_error "Error: log_level must be a number between 0 and 3."
    help_in_box
    exit 1
fi

# File with steps logs
file_log="${path_log}steps.log"
> "${file_log}"


# Function for levels

with_level() {
    local log_level_command=$1
    local pokaz_command=$2
    shift 2
    local message="$*"

    # Print to the console
    if [ "${log_level_command}" -le "${log_level}" ]; then
        $pokaz_command "$message"
    fi

    $pokaz_command "$message" | sed 's/\x1b\[[0-9;]*m//g' >> "$file_log"
}

# Handling accessions
genome_extensions=('fasta' 'fna' 'fa' 'fas')

if [ ! -d "${path_in}" ]; then
    pokaz_error "Error: Directory ${path_in} does not exist."
    exit 1
fi

# All accessions from the folder
acc_set=()
for ext in "${genome_extensions[@]}"; do
    for file in "$path_in"/*."$ext"; do
        if [[ -f "$file" ]]; then
            basename=$(basename "$file" ".$ext")
            acc_set+=("$basename")
        fi
    done
done

# Check the input folder
if [ ${#acc_set[@]} -eq 0 ]; then
    pokaz_error "Error: No files with the specified extensions found in ${path_in}. Checked extensions: ${genome_extensions[*]}"
    exit 1
fi

# Target accessions from the file
acc_target=()

if [ -n "${acc_file}" ] && ! [ -f "${acc_file}" ]; then
    pokaz_error "Error: File '${acc_file}' does not exist"
    exit 1
fi

if [ -n "${acc_file}" ] && [ -f "${acc_file}" ]; then
    with_level 2 pokaz_message "File with accessions is provided"
    # Read names from the file into an array
    while IFS= read -r name || [ -n "$name" ]; do
        [ -z "$name" ] && continue  # skip empty lines
        acc_target+=("$name")
    done < "$acc_file"
fi

# Check if acc_target is not empty
if [ ${#acc_target[@]} -ne 0 ]; then
    # Find common elements between acc_set and acc_target
    common_acc=()
    for acc in "${acc_target[@]}"; do
        if [[ " ${acc_set[@]} " =~ " ${acc} " ]]; then
            common_acc+=("$acc")
        else
            with_level 1 pokaz_attention "Warning: ${acc} from acc_target is not found in acc_set"
        fi
    done

    # Update acc_set with common elements
    acc_set=("${common_acc[@]}")
fi

# Check Intersecton
if [ ${#acc_set[@]} -eq 0 ]; then
    pokaz_error "Error: No common accessions found in ${acc_file} file and ${path_in} folder"
    exit 1
fi

# Handling reference genomes in PRE and REF modes
if [ "${mode_pangen}" != "${name_mode_msa}" ]; then

    # Chech that the reference-genome folder exists
    if [ ! -d "${path_ref}" ]; then
        pokaz_error "Error: Directory ${path_ref} does not exist."
        exit 1
    fi

    # Check that the reference file exists
    file_found=false
    for ext in "${genome_extensions[@]}"; do
        if [ -f "${path_ref}${ref_name}.${ext}" ]; then
            file_found=true
            break
        fi
    done

    if [ "$file_found" = false ]; then
        pokaz_error "Error: No reference genome ${ref_name} was found in ${path_ref}. Pass the -ref argument with no explicit FASTA suffix."
        exit 1  
    fi

    refs_all=("${ref_name}")

# Handling reference genomes in Pangenome modes
else
    # Check the number of reference genomes for randomization
    if [ -z "${ref_num}" ]; then
        ref_num=2
    fi

    if ! [[ "$ref_num" =~ ^[0-9]+$ ]]; then
        pokaz_error "Error: Number of reference genomes is not a number."
        exit 1
    fi

    if (( 10#$ref_num < 2 )); then
        pokaz_error "Error: Number of reference genomes (-nref) should be at least 2."
        exit 1
    fi

    with_level 2 pokaz_message "Number of genomes for randomization: ${ref_num}"

    # Check if ref_num is greater than the number of genomes in acc_set
    if (( ref_num > ${#acc_set[@]} )); then
        pokaz_error "Error: ref_num ($ref_num) is greater than the number of available genomes (${#acc_set[@]}) in acc_set."
        exit 1
    fi

    # Check if reference genomes are set up
    if [[ -z "$ref_set" ]]; then
        # Take the first ref_num genomes
        refs_all=("${acc_set[@]:0:$ref_num}")
    else 
        # Split the value of ref_set into separate words
        IFS=',' read -ra refs_all <<< "$ref_set"

        # Check if the number of reference genomes is sufficient
        if (( ${#refs_all[@]} < $ref_num )); then
            genomes_needed=$((ref_num - ${#refs_all[@]}))
            with_level 1 pokaz_attention "Not enough reference genomes. Adding $genomes_needed genome(s)."

            # Add genomes from acc_set to refs_all to satisfy the number of ref_num, ensuring no repeats
            for genome in "${acc_set[@]}"; do
                if (( ${#refs_all[@]} >= ref_num )); then
                    break
                fi
                if [[ ! " ${refs_all[@]} " =~ " ${genome} " ]]; then
                    refs_all+=("$genome")
                fi
            done
        fi

    fi

    # Print the selected reference genomes for verification
    with_level 1 pokaz_message "Names of genomes for randomization: $(IFS=,; echo "${refs_all[*]}")"

fi

# Number of chromosomes

# echo "Num_Chr $nchr Num_Chr_Ref $nchr_ref"
if [ -z "${nchr}" ] && [ -z "${nchr_ref}" ]; then  # Both nchr and nchr_ref are not defined.
    # Try to define options for number of chromosomes
    with_level 2 pokaz_stage "Define the number of chromosomes..."

    if [ "${mode_pangen}" == "${name_mode_pre}" ]; then  # PRE mode
        nchr=0
        nchr_ref=0
    else   # REF and PAN mode
        # Define from files
        # Count the number of chromosomes in files
        counts=()
        counts_acc=()
        with_level 2 pokaz_message "Accession Number_of_Chromosomes"
        for ext in "${genome_extensions[@]}"; do
            # Loop over each element in acc_set
            for acc in "${acc_set[@]}"; do
                # Find the file with the current acc and extension
                file="$path_in/${acc}.${ext}"
                
                # Check if the file exists
                if [[ -f "$file" ]]; then
                    count=$(grep -c '^>' "$file")
                    with_level 2 pokaz_message "${acc}  ${count}"
                    counts+=("$count")
                    counts_acc+=("${acc}: ${count}")
                fi
            done
        done

        # If the number of chromosomes in genomes vary, raise an error
        if [[ $(echo "${counts[@]}" | tr ' ' '\n' | uniq | wc -l) -eq 1 ]]; then
            nchr=${counts[0]}
            nchr_ref=${nchr}
        else
            pokaz_error "Number of chromosomes: ${counts_acc[*]}"
            pokaz_error "Error: Genomes have different number of chromosomes. Please change files or specify the number -nchr."
            help_in_box
            exit 1
        fi
    fi

elif [ -z "${nchr}" ] && [ ! -z "${nchr_ref}" ]; then  # nchr_ref is defined.
    pokaz_error "Error: -nchr not defined, when -nchr_ref is defined ."
    help_in_box
    exit 1
elif [ ! -z "${nchr}" ] && [ -z "${nchr_ref}" ]; then  # nchr is defined.
    nchr_ref=${nchr}
fi

# # Check the number of chromosomes in the reference genome
# if [[ ${nchr_ref} -ne 0 ]]; then
#     for ref_name in "${refs_all[@]}"; do
#         for ext in "${genome_extensions[@]}"; do
#             # Find the file with the current acc and extension
#             file="${path_ref}/${ref_name}.${ext}"
#             # Check if the file exists
#             if [[ -f "$file" ]]; then
#                 count=$(grep -c '^>' "$file")
#                 if [[ ${count} -lt ${nchr_ref} ]]; then
#                     pokaz_error "Error: Number of chromosomes in the reference genome ${ref_name} is ${count}. Must be at least ${nchr_ref}."
#                     exit 1
#                 fi
#             fi
#         done
#     done
# fi

# # Check the number of chromosomes in the accessions genome
# if [[ ${nchr} -ne 0 ]]; then
#     for acc_name in "${acc_set[@]}"; do
#         for ext in "${genome_extensions[@]}"; do
#             # Find the file with the current acc and extension
#             file="${path_in}/${acc_name}.${ext}"
            
#             # Check if the file exists
#             if [[ -f "$file" ]]; then
#                 count=$(grep -c '^>' "$file")
#                 if [[ ${count} -lt ${nchr} ]]; then
#                     pokaz_error "Error: Number of chromosomes in the reference genome ${acc_name} is ${count}. Must be at least ${nchr}."
#                     exit 1
#                 fi
#             fi
#         done
#     done
# fi


# Define Combinations
# pokaz_stage "Define Combinations"

# File with combinations
file_combinations="${path_inter}combinations.txt"

if [ -z "${comb_file}" ]; then

    # Free up this file
    > ${file_combinations}

    if [[ "${one2one}" == 'T' ]]; then
        if [ "$nchr" != "$nchr_ref" ]; then
            pokaz_error "Error: ${nchr} and ${nchr_ref} should be equal"
            exit 1
        fi

        # Write combinations
        if [ "$nchr" -ne 0 ]; then
            # Write combinations
            for N in $(seq 1 $nchr); do
                echo -e "${N}\t${N}" >> ${file_combinations}
            done
        fi

    else
        # Write combinations
        if [ "$nchr" -ne 0 ] && [ "$nchr_ref" -ne 0 ]; then
            for N in $(seq 1 $nchr); do
                for M in $(seq 1 $nchr_ref); do
                    echo -e "${N}\t${M}" >> ${file_combinations}
                done
            done
        fi
    fi

    option_combinations=" --combinations ${file_combinations}"
else
    # The provided file can be the same file
    if [ ! "${comb_file}" -ef "${file_combinations}" ]; then
        cp ${comb_file}  ${file_combinations}
    fi
    option_combinations=" --combinations ${file_combinations}"
fi

# File with accessions
file_accessions="${path_inter}accessions.txt"
printf "%s\n" "${acc_set[@]}" > "${file_accessions}"

# Add reference is it's in path_in, but not in accessions file.
if [[ "$path_ref" == "$path_in" ]]; then
    for s in "${refs_all[@]}"; do
        if [[ ! " ${acc_set[@]} " =~ " $s " ]]; then
            printf "%s\n" "$s" >> "${file_accessions}"
        fi
    done
fi


# Handling parts

# Default parameters
p_ident="${p_ident:-85}"  
p_ident_gap="${p_ident_gap:-85}"  
part_len="${part_len:-1000}"
max_len_gap="${max_len_gap:-25000}"
extra_aligner="${extra_aligner:-D}"
if [[ $extra_aligner != D && $extra_aligner != Dplus ]]; then
    pokaz_error "Error: -extra_aligner should be D or Dplus, not '${extra_aligner}'"
    exit 1
fi
# ---- word_size defaults (tuned 2026-07-10; override with -word_size / -word_size_gap) ----
# STEP 3 (parts vs reference): 28  -> coarse seeding; coverage is INSENSITIVE to this (gap-fill
#                                     recovers what coarse seeding misses), so pick it for speed.
# STEP 7 (gaps blast):         15  -> gentle sensitivity; each step down (15->11) buys only ~0.1-0.3pp
#                                     coverage for a big step7+step8 cost (wsg=11 floods merge).
# 1-core sweep, Anopheles (qry 246.8 Mb) x Drosophila (qry 134.5 Mb), full pipeline:
#   ws  wsg   Anoph total/cov     Dros total/cov
#   28  28    729s / 80.06%       278s / 92.79%
#   28  20    750s / 80.28%       289s / 92.85%
#   28  15    799s / 80.40%       291s / 92.87%   <- DEFAULT (speed/coverage knee)
#   28  11   1011s / 80.62%       354s / 92.90%   (strict max coverage; +212s Anoph for +0.22pp)
#   20  11   1135s / 80.64%       369s / 92.90%   (previous default)
#   15  11   1560s / 80.65%       493s / 92.91%   (ws=15 is a trap: 2.5x slower, ~0 coverage gain)
w_size="${w_size:-28}"          # STEP 3 parts-vs-reference word_size (coverage-insensitive -> max for speed)
w_size_gap="${w_size_gap:-15}"  # STEP 7 gaps-blast word_size (knee of the speed/coverage curve)

# Filter repeats

if [ "${purge_reps}" == "F" ]; then
    option_purge_reps=" "
elif [ "${purge_reps}" == "T" ]; then
    option_purge_reps=" --purge.reps T"
else
    pokaz_error "Error: purge_reps must be either 'F' or 'T'."
    help_in_box
    exit 1
fi

if [ -z "${flag_rev}" ]; then
    option_mirror=" "
else
    path_parts="$path_parts_mirror"
    option_mirror=" --purge.reps T"
fi

# Reverse parts
if [ -z "${rev}" ]; then
    option_rev=" "
else
    option_rev=" --rev T "
fi


cores="${cores:-1}"


# MESSAGES

if [ "${mode_pangen}" == "${name_mode_pre}" ]; then  # PRE mode
    message_mode="Pannagram runs in the PRELIMINARY mode with reference $ref_name."
elif [ "${mode_pangen}" == "${name_mode_ref}" ]; then  # PRE mode
    message_mode="Pannagram runs in the REFERENCE-based mode with reference $ref_name."
elif [ "${mode_pangen}" == "${name_mode_msa}" ]; then  # PRE mode
    message_mode="Pannagram runs in the REFERENCE-FREE Alignment mode (Pangenome Alignment)."
else 
    with_level 0 pokaz_error "Error: Wrong running mode"
    help_in_box
    exit 1
fi

with_level 1 pokaz_attention ${message_mode}

with_level 2 pokaz_message "Number of chromosomes: ${nchr}"
with_level 2 pokaz_message "Number of cores: ${cores}"


# Check previous command
# pokaz_stage "Setup Logs"
file_params="${path_log}command.log"
# Fingerprint of the set of genomes (order does not matter)
cur_acc_hash=$(printf "%s\n" "${acc_set[@]}" | LC_ALL=C sort | cksum | cut -d' ' -f1)
aligner="${PANNAGRAM_ALIGNER}"
extra_reset_steps=()

if [[ -f "$file_params" ]]; then

    # Loading previous parameters
    source "$file_params"

    # No -fastga/-blast: the project goes on with its own aligner;
    # projects before this check were made with BLAST or have no record
    aligner="${aligner:-${prev_aligner:-blast}}"
    if [[ "${prev_aligner:-blast}" != "$aligner" ]]; then
        pokaz_error "Error: Aligner has been changed: ${prev_aligner:-blast} -> $aligner. Use another -path_project."
        exit 1
    fi

    # Another aligner of the extra fragments: the extra stages are recomputed from
    # comb_12_extra1 (pan and comb_11_extra1 stay). Projects before this option used D.
    if [[ "${prev_extra_aligner:-D}" != "$extra_aligner" ]]; then
        with_level 1 pokaz_attention "Aligner of the extra fragments: ${prev_extra_aligner:-D} -> ${extra_aligner}, the extra stages from comb_12_extra1 are recomputed"
        for id in comb_12_extra1 comb_13_extra1 comb_11_extra2 comb_12_extra2 \
                  comb_13_extra2 comb_14_trans_extra2; do
            if [[ -f ${path_log}${id}_done ]] || compgen -G "${path_log}${id}/*" >/dev/null; then
                extra_reset_steps+=("$id")
            fi
        done
    fi

    if [[ "$prev_mode_pangen" != "$mode_pangen" ]]; then
        if [[ "$prev_mode_pangen" == "$name_mode_ref" && "$mode_pangen" == "$name_mode_pre" ]]; then
            rm -f "${path_log}"/*_done
        fi

        if [[ "$prev_mode_pangen" == "$name_mode_msa" && "$mode_pangen" != "$name_mode_msa" ]]; then
            rm -f "${path_log}"/*_done
        fi
    fi

    if [[ "$(canonical_path "$prev_path_in")" != "$(canonical_path "$path_in")" || \
          "$prev_part_len" != "$part_len" || \
          "$prev_p_ident_gap" != "$p_ident_gap" || \
          "$prev_purge_reps" != "$purge_reps" || \
          "$prev_p_ident" != "$p_ident"  ]]; then
        pokaz_error "Error: One or more parameters have been changed!"
        
        [[ "$prev_path_in" != "$path_in" ]] && pokaz_attention "path_in: $prev_path_in -> $path_in"
        [[ "$prev_part_len" != "$part_len" ]] && pokaz_attention "part_len: $prev_part_len -> $part_len"
        [[ "$prev_p_ident_gap" != "$p_ident_gap" ]] && pokaz_attention "p_ident_gap: $prev_p_ident_gap -> $p_ident_gap"
        [[ "$prev_purge_reps" != "$purge_reps" ]] && pokaz_attention "purge_reps: $prev_purge_reps -> $purge_reps"
        [[ "$prev_p_ident" != "$p_ident" ]] && pokaz_attention "p_ident: $prev_p_ident -> $p_ident"
        
        exit 1
    fi

    # Genomes, references and chromosomes. The previous values are recorded only by newer
    # runs: without a record there is nothing to compare. The log is not rewritten on a stop,
    # so after the parameters are restored the run goes on from the place it stopped.
    if [[ "${prev_mode_pangen}" == "${mode_pangen}" ]]; then
        changed=0
        if [[ -n "${prev_acc_hash+x}" && "${prev_acc_hash}" != "${cur_acc_hash}" ]]; then
            pokaz_attention "genomes: the set of genomes in path_in has changed ($prev_acc_n -> ${#acc_set[@]})"
            changed=1
        fi
        if [[ -n "${prev_refs+x}" && "${prev_refs}" != "${refs_all[*]}" ]]; then
            pokaz_attention "references: ${prev_refs} -> ${refs_all[*]}"
            changed=1
        fi
        if [[ -n "${prev_nchr+x}" && "${prev_nchr}" != "${nchr}" ]]; then
            pokaz_attention "nchr: ${prev_nchr} -> ${nchr}"
            changed=1
        fi
        if [[ $changed -eq 1 ]]; then
            pokaz_error "Error: The genomes, references or chromosomes differ from the previous run, the finished steps would be mixed with the new input. Restore them to go on from the stopped place, or use another -path_project."
            exit 1
        fi
    fi

    # These ones are changed on purpose sometimes (to recompute only the late steps): warn only
    [[ -n "${prev_w_size+x}" && "${prev_w_size}" != "${w_size}" ]] && \
        with_level 1 pokaz_attention "Warning: w_size ${prev_w_size} -> ${w_size}, the finished steps keep the old value"
    [[ -n "${prev_w_size_gap+x}" && "${prev_w_size_gap}" != "${w_size_gap}" ]] && \
        with_level 1 pokaz_attention "Warning: w_size_gap ${prev_w_size_gap} -> ${w_size_gap}, the finished steps keep the old value"
fi

# FastGA on whole genomes, -blast for BLAST of parts
aligner="${aligner:-fastga_whole}"
PANNAGRAM_ALIGNER="${aligner}"

echo "prev_mode_pangen=${mode_pangen}" > "$file_params"
echo "prev_path_in=${path_in}" >> "$file_params"
echo "prev_part_len=${part_len}" >> "$file_params"
echo "prev_purge_reps=${purge_reps}" >> "$file_params"
echo "prev_p_ident=${p_ident}" >> "$file_params"
echo "prev_p_ident_gap=${p_ident_gap}" >> "$file_params"
echo "prev_aligner=${aligner}" >> "$file_params"
echo "prev_extra_aligner=${extra_aligner}" >> "$file_params"
echo "prev_acc_hash=${cur_acc_hash}" >> "$file_params"
echo "prev_acc_n=${#acc_set[@]}" >> "$file_params"
echo "prev_refs=\"${refs_all[*]}\"" >> "$file_params"
echo "prev_nchr=${nchr}" >> "$file_params"
echo "prev_w_size=${w_size}" >> "$file_params"
echo "prev_w_size_gap=${w_size_gap}" >> "$file_params"

# Aligner for the parts and the gaps steps: FastGA on whole genomes (default) or BLAST.
# PANNAGRAM_ALIGNER=fastga runs the *_ga.sh twins, which write the same
# BLAST-format tables, so everything downstream is unchanged.
# PANNAGRAM_ALIGNER=fastga_whole: FastGA on whole genomes, no parts at all
# (query_03_fastga_whole_ga.sh + synteny_01_majoir_ga.R).
# Gaps are short: FastGA pays its fixed cost on each of them, so with fastga_whole
# the gaps stay with BLAST.
script_parts="query_03_blast_parts"
script_maj="synteny_01_majoir"
script_gaps="synteny_03_get_gaps"
script_merge="synteny_05_merge_gaps"
gaps_suffix=""
name_aln_parts="BLAST of parts"
name_aln_gaps="BLAST of gaps"
if [ "${PANNAGRAM_ALIGNER}" == "fastga" ]; then
    aln_suffix="_ga"
    gaps_suffix="_ga"
    name_aln_parts="FastGA of parts"
    name_aln_gaps="FastGA of gaps"
    with_level 1 pokaz_message "Aligner: FastGA"
elif [ "${PANNAGRAM_ALIGNER}" == "fastga_whole" ]; then
    aln_suffix="_ga"
    if [ -z "${flag_rev}" ]; then
        script_parts="query_03_fastga_whole"
        script_maj="synteny_01_majoir_ga"
        script_gaps="synteny_03_get_gaps_ga"
        script_merge="synteny_05_merge_gaps_ga"
        name_aln_parts="FastGA of whole genomes"
    else
        name_aln_parts="FastGA of parts"
    fi
    with_level 1 pokaz_message "Aligner: FastGA, whole genomes"
else
    aln_suffix=""
    with_level 1 pokaz_message "Aligner: BLAST"
fi


# Check Steps
with_level 2 pokaz_stage "Check Steps"

# Checkpoints used to be named after the step NUMBER; a project made by an older
# version is brought over to the number-free layout before anything is inspected.
migrate_legacy_step_markers "${path_log}"

# msa_heuristics migration preflight. The long loci used to be aligned by MAFFT
# (comb_07_long) and refined by comb_08; now one step (comb_07_msa_heuristics)
# aligns them with Boundary D. Results built from the old alignments must not
# survive, so the steps downstream of it are reset. Check before -s removes evidence.
step_heur=15   # number of the comb_07_msa_heuristics step
prepare_heur_upgrade() {
    local id i f
    local -a stale=()
    # The log folder of the new step exists once it has started: the project is
    # migrated already, even if a rerun with -s has removed its marker.
    if [[ -f ${path_log}comb_07_msa_heuristics_done || -d ${path_log}comb_07_msa_heuristics ]]; then
        return 0
    fi
    for id in comb_09_combine comb_10_final comb_14_trans_pan \
              comb_{11,12,13}_extra{1,2} comb_14_trans_extra2; do
        if [[ -f ${path_log}${id}_done.heur-reset && ! -f ${path_log}${id}_done ]]; then
            continue
        fi
        if [[ -f ${path_log}${id}_done ]] || compgen -G "${path_log}${id}/*" >/dev/null; then
            stale+=("$id")
        fi
    done
    if (( ${#stale[@]} == 0 )); then
        return 0
    fi

    # The new step aligns the sequences of comb_05 again: a completed project
    # may already have discarded them.
    if (( step_start == 0 || step_start >= step_heur )); then
        for ((i=1; i<=nchr; i++)); do
            [[ -s ${path_inter_msa}loci_large_${i}_${i}.txt ]] || continue
            while read -r f; do
                if [[ ! -f $f ]]; then
                    echo "Missing sequences of the long loci for chromosome $i: $f. Restore inter_synteny or rebuild from the original inputs with -s 1 -cleanup." >&2
                    return 1
                fi
            done < "${path_inter_msa}loci_large_${i}_${i}.txt"
        done
    fi
    if [[ $clean != T ]] || (( step_start == 0 || step_start > step_heur )); then
        echo "Alignments of the long loci were made by MAFFT. Restart pannagram with -s ${step_heur} -cleanup to rebuild them with msa_heuristics and the dependent results." >&2
        return 1
    fi
    heur_upgrade_steps=("${stale[@]}")
}

heur_upgrade_steps=()
prepare_heur_upgrade || exit 1

# Define the log directory
step_files=$(find "${path_log}" -maxdepth 1 -type f -name "*_done")

if [[ $step_start -eq 0 ]]; then

    # If there is at least one matching file
    if [[ -n "$step_files" ]]; then

        max_step=0  # Initialize to 0
        for file in $step_files; do
            # The number the step had when the marker was written
            step_num=$(step_marker_number "$file")
            [[ -n "$step_num" ]] || continue

            # Check if the extracted number is the highest found so far
            if [[ $step_num -gt $max_step ]]; then
                max_step=$step_num
            fi
        done

        # Assign the maximum found value to step_start
        step_start=$((max_step + 1))
    else
        step_start=1
    fi

    # Only a hint for the display and for `-one_step`: which steps actually run
    # is decided per step by its own marker, so a renumbering after this project
    # was started cannot make a finished step look unfinished any more.

else
    # Remove all done files from the start
    if [[ -n "$step_files" ]]; then
        # If the previous tep does not exist - error
        step_prev=$((step_start - 1))
        if [[ $step_prev -ne 0 ]]; then
            step_prev_done="F"
            for file in $step_files; do
                if [[ "$(step_marker_number "$file")" == "$step_prev" ]]; then
                    step_prev_done="T"
                    break
                fi
            done
            if [[ "$step_prev_done" != "T" ]]; then
                pokaz_error "Error: Step ${step_prev} was not done."
                exit 1
            fi
        fi

        for file in $step_files; do

            step_num=$(step_marker_number "$file")
            [[ -n "$step_num" ]] || continue

            # Steps after step_end depend on the recomputed ones: they are removed too
            if [[ $step_num -ge $step_start ]]; then
                # echo ${file}
                rm ${file}
            fi
        done

    fi 
fi

# Persist the authorized cleanup across a bounded run or interruption.
# A stage consumes its reset flag only after clearing its own logs and outputs.
if (( ${#heur_upgrade_steps[@]} )); then
    for id in "${heur_upgrade_steps[@]}"; do
        touch "${path_log}${id}_done.heur-reset"
        rm -f "${path_log}${id}_done" "${path_log}${id}_done.single-reset"
    done
    # Markers of the MAFFT steps: they must not pass the check of the previous step
    rm -f "${path_log}comb_07_long_done" "${path_log}comb_08_mafft2_done" "${path_log}comb_08_mafft2_single_done"
fi
# The same reset after a change of -extra_aligner
for id in "${extra_reset_steps[@]}"; do
    touch "${path_log}${id}_done.heur-reset"
    rm -f "${path_log}${id}_done"
done

if [ "$step_end" -ne 100 ]; then
    with_level 1 pokaz_attention "Attention: the pipeline runs until step ${step_end}";
fi

if [ "$one_step" == "T" ]; then
    with_level 1 pokaz_attention "Attention: running only one step!";
    step_end=${step_start}
fi

with_level 2 pokaz_message "Start End: ${step_start} ${step_end}"

# Check start and end
if [ "$step_start" -gt "$step_end" ]; then
    echo "Error: step_start ($step_start) is greater than step_end ($step_end)"
    exit 1
fi


# ╔═══════════════════════════════════════════════════════════════════════════════════╗  /\_/\  
# ║                                                                                   ║ ( o.o ) 
# ║                                  MAIN PIPELINE                                    ║  > ^ <
# ║                                                                                   ║ /     \
# ╚═══════════════════════════════════════════════════════════════════════════════════╝ \_____/

# ┌───────────────────────────────────────────────────────────────────────────┐
# │                         CHROMOSOMES & PARTS                               │
# └───────────────────────────────────────────────────────────────────────────┘
    

if [ "${mode_pangen}" == "${name_mode_pre}" ]; then 
    flag_chr_anal="T"
else
    flag_chr_anal="F"
fi 

step_num=1

# Split query fasta into chromosomes

with_level 1 pokaz_stage "Step ${step_num}. Genomes into chromosomes."

mkdir -p "${path_chrom}"

# Logs
step_name="step${step_num}_query_01"   # display only
set_step_paths "query_01"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # Clean up the output folders
    if   [ "$clean" == "T" ]; then 
        touch ${path_chrom}fake.fasta
        touch ${path_chrom}fake.txt
        touch ${path_log_step}fake.log

        rm -f ${path_chrom}*fasta
        rm -f ${path_chrom}*txt
        rm -f ${path_log_step}*
    fi

    # Run the step
    bash $INSTALLED_PATH/pangen/query_01_to_chr.sh --path.in ${path_in} --path.out ${path_chrom} \
            --cores ${cores}  \
            --n.chr ${nchr}  \
            --accessions ${file_accessions} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --f.chr.anal ${flag_chr_anal}

    # Done
    mark_step_done
fi


# Split reference fasta into chromosomes if additionally needed
if [[ "${path_in}" != "${path_ref}" || "$nchr_ref" != "$nchr" ]]; then

    with_level 1 pokaz_stage "Additional step. Reference genome into chromosomes."  # IT SHOULD BE INSIDE THE "IF"
    for ref0 in "${refs_all[@]}"; do

        # Logs
        step_name="step${step_num}_query_01_refpart_${ref0}"   # display only
        set_step_paths "query_01_refpart_${ref0}"
        mkdir -p ${path_log_step}

        # Start
        if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

            if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
                with_level 2 pokaz_attention "Reference ${ref0}"
            fi

            # Temporary file to analyse only the reference genome from the folder
            file_acc_ref=${path_inter}ref_acc.txt
            echo "${ref0}" > ${file_acc_ref}

            # Run the step
            bash $INSTALLED_PATH/pangen/query_01_to_chr.sh \
                    --path.in ${path_ref} \
                    --path.out ${path_chrom}   \
                    --cores ${cores} \
                    --accessions ${file_acc_ref} \
                    --n.chr ${nchr_ref}  \
                    --path.log ${path_log_step} --log.level ${log_level}

            # Remove the temporary file
            rm ${file_acc_ref}

            # Done
            mark_step_done
        fi
    done
fi

# ORF-Finder
if [ ! -z "${flag_orf}" ]; then

    with_level 1 pokaz_stage "Additional step. Get all ORFs."

    # Logs
    step_name="step${step_num}_query_01_orf"   # display only
    set_step_paths "query_01_orf"
    mkdir -p ${path_log_step}

    # Start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        mkdir -p "${path_orf}"

        # Clean up the output folders
        if   [ "$clean" == "T" ]; then 
            touch ${path_orf}fake.fasta
            touch ${path_log_step}fake.log

            rm -f ${path_orf}*fasta
            rm -f ${path_log_step}*
        fi

        # Run the step
        Rscript $INSTALLED_PATH/pangen/query_01_to_orf.R  \
                --path.chr ${path_chrom}  \
                --path.orf ${path_orf} \
                --cores ${cores}  \
                --n.chr ${nchr}  \
                --accessions ${file_accessions} \
                --path.log ${path_log_step} --log.level ${log_level}

        # Done
        mark_step_done
    fi
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# -------------------------------------------------
# Split query chromosomes into parts

if [ "${PANNAGRAM_ALIGNER}" == "fastga_whole" ] && [ -z "${flag_rev}" ]; then
    with_level 1 pokaz_stage "Step ${step_num}. Skipped. Chromosomes into parts: not needed for FastGA of whole genomes."
else
    with_level 1 pokaz_stage "Step ${step_num}. Chromosomes into parts."
fi

# Logs
step_name="step${step_num}_query_02"   # display only
set_step_paths "query_02"
mkdir -p ${path_log_step}

# Start
mkdir -p "$path_parts"

if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # Clean up the output folders
    if   [ "$clean" == "T" ]; then 
        touch ${path_parts}fake.fasta
        touch ${path_log_step}fake.log

        rm -f ${path_parts}*fasta
        rm -f ${path_log_step}*
    fi

    # Run the step (no parts for FastGA on whole genomes)
    if [ "${PANNAGRAM_ALIGNER}" == "fastga_whole" ] && [ -z "${flag_rev}" ]; then
        with_level 2 pokaz_message "FastGA on whole genomes: no parts."
    else
    Rscript $INSTALLED_PATH/pangen/query_02_to_parts.R --path.chr ${path_chrom} \
            --path.parts ${path_parts} \
            --part.len $part_len \
            --cores ${cores} \
            --accessions ${file_accessions} \
            --n.chr ${nchr}  \
            ${option_purge_reps}  \
            ${option_mirror}  ${option_rev}  \
            --path.log ${path_log_step} --log.level ${log_level}
    fi

    # Done
    mark_step_done

fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ┌───────────────────────────────────────────────────────────────────────────┐
# │                         REFERENCE-BASED                                   │
# └───────────────────────────────────────────────────────────────────────────┘
# Blast parts on the reference genome

with_level 1 pokaz_stage "Step ${step_num}. ${name_aln_parts} against the reference genome."
for ref0 in "${refs_all[@]}"; do

    # Paths
    path_blast_parts="${path_blast}/parts/${ref0}/"
    mkdir -p $path_blast_parts
    
    # Logs
    step_name="step${step_num}_query_03_blast_${ref0}"   # display only
    set_step_paths "query_03_blast_${ref0}"
    mkdir -p $path_log_step

    # Start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # with_level 1 pokaz_message "NOTE: if this stage takes relatively long, use -purge_repeats -s 2 to mask highly repetative regions"

        if [[ $option_purge_reps =~ ^[[:space:]]*$ ]]; then
            with_level 2 pokaz_message "NOTE: if this stage takes relatively long, use -purge_repeats -s $((${step_num}-1)) to mask highly repetative regions"
        fi
    
        # ---- Clean up the output folders ----
        if   [ "$clean" == "T" ]; then 
            touch ${path_blast_parts}fake.txt
            touch ${path_log_step}fake.log

            rm -f ${path_blast_parts}*txt
            remove_dir_if_exists "${path_blast_parts}chunks/"
            rm -f ${path_log_step}*
        fi    

        # ---- Create a database on the reference genome ----
        if [ -z "${aln_suffix}" ]; then
            with_level 2 pokaz_message "Create BLAST databases."
        fi

        # Check if there are any files matching the pattern
        shopt -s nullglob
        files=(${path_chrom}${ref0}_chr*fasta)
        shopt -u nullglob

        if [ ${#files[@]} -eq 0 ]; then
            with_level 0 pokaz_error "Error: No files matching the pattern ${path_chrom}${ref0}_chr*fasta"
            exit 1
        fi

        # Iterate over each file and create the database
        for file in "${files[@]}"; do
            # Check if the BLAST database files already exist
            if [ -z "${aln_suffix}" ] && [ ! -f "${file}.nin" ]; then
                makeblastdb -in ${file} -dbtype nucl > /dev/null
            fi
        done

        # ---- Run BLAST ----

        with_level 2 pokaz_message "Run ${name_aln_parts}."

        # Blast parts on the reference genome
        $INSTALLED_PATH/pangen/${script_parts}${aln_suffix}.sh \
                -path_chrom ${path_chrom} \
                -path_parts ${path_parts} \
                -path_result ${path_blast_parts} \
                -combinations ${file_combinations} \
                -accessions ${file_accessions} \
                -ref ${ref0} \
                -p_ident ${p_ident} \
                -word_size ${w_size} \
                -cores ${cores} \
                -path_log ${path_log_step}

        # Done
        mark_step_done
        # rm -rf ${path_parts} 
        
    fi

    # Remove reference-dependent variables
    unset path_blast_parts

done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Search for the mirror universe
if [ ! -z "${flag_rev}" ]; then
    with_level 1 pokaz_message "Pannagram's Mirror mode is done."
    exit
fi

# First round of alignments
with_level 1 pokaz_stage "Step ${step_num}. Alignment-1: Remaining syntenic (major) matches."
for ref0 in "${refs_all[@]}"; do
    
    # Paths
    path_blast_parts="${path_blast}/parts/${ref0}/"
    path_alignment_ref="$path_alignment${ref0}/"
    mkdir -p ${path_alignment_ref}

    # Logs
    step_name="step${step_num}_synteny_01_maj_${ref0}"   # display only
    set_step_paths "synteny_01_maj_${ref0}"
    mkdir -p ${path_log_step}

    # Start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # Clean up the output folders
        if   [ "$clean" == "T" ]; then 
            touch ${path_alignment_ref}fake.rds
            touch ${path_log_step}fake.log

            rm -f ${path_alignment_ref}*rds
            rm -f ${path_log_step}*
        fi    
        
        # Run the step
        Rscript $INSTALLED_PATH/pangen/${script_maj}.R  \
                --path.blast ${path_blast_parts} \
                --path.aln ${path_alignment_ref} \
                --ref ${ref0}   \
                --combinations ${file_combinations} \
                --accessions ${file_accessions} \
                --cores ${cores} \
                --path.log ${path_log_step} \
                --log.level ${log_level} \
                --path.suspect "${path_suspect}${ref0}/"

        # Done
        mark_step_done
    fi

    # Remove reference-dependent variables
    unset path_blast_parts
    unset path_alignment_ref

done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Blast of parts is not needed anymore
if [ "$keep_inter" != "T" ]; then
    with_level 2 pokaz_message "Removing intermediate files."
    for ref0 in "${refs_all[@]}"; do
        remove_dir_if_exists "${path_blast}/parts/${ref0}/"
    done
    remove_dir_if_empty "${path_blast}/parts"
    remove_dir_if_empty "${path_blast}"
fi

# Plotting

if [ "${no_plot}" == "T" ]; then
with_level 1 pokaz_stage "Step ${step_num}. Skipped. Plotting the results: -no_plot flag is set."
else
with_level 1 pokaz_stage "Step ${step_num}. Plotting the results."
for ref0 in "${refs_all[@]}"; do

    mkdir -p "${path_plots_pairwise}"

    # Paths
    path_alignment_ref="$path_alignment${ref0}/"
    path_plots_ref="${path_plots_pairwise}${ref0}/"
    mkdir -p $path_plots_ref
    
    # Logs
    step_name="step${step_num}_synteny_02_plot_${ref0}"   # display only
    set_step_paths "synteny_02_plot_${ref0}"
    mkdir -p ${path_log_step}

    # Step start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # ---- Clean up the output folders ----
        if [ "$clean" == "T" ]; then 
            touch ${path_plots_ref}fake.pdf
            touch ${path_log_step}fake.log

            rm -f ${path_plots_ref}*pdf
            rm -f ${path_log_step}*
        fi    

        # Run the step
        Rscript $INSTALLED_PATH/pangen/synteny_02_plot.R \
                --ref ${ref0} \
                --path.chr ${path_chrom} \
                --path.plot ${path_plots_ref} \
                --path.aln ${path_alignment_ref} \
                --accessions ${file_accessions} \
                --path.log ${path_log_step} \
                --log.level ${log_level} \
                --cores ${cores}

        # Done
        mark_step_done
        
    fi

    # Remove reference-dependent variables
    unset path_alignment_ref
    unset path_plots_ref

done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ========== PRE mode stops here ==========
if [ "${mode_pangen}" == "${name_mode_pre}" ]; then 
    with_level 1 pokaz_message "Pannagram's PREliminary mode is done."
    exit
fi 

# FILL THE GAPS
# Get sequences between the synteny blocks

with_level 1 pokaz_stage "Step ${step_num}. Get gaps between syntenic matches."
for ref0 in "${refs_all[@]}"; do        

    # Paths
    path_alignment_ref="$path_alignment${ref0}/"
    path_gaps=${path_blast}/gaps/${ref0}/
    mkdir -p ${path_gaps}

    # Logs
    step_name="step${step_num}_synteny_03_get_gaps_${ref0}"   # display only
    set_step_paths "synteny_03_get_gaps_${ref0}"
    mkdir -p ${path_log_step}

    # Step start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # ---- Clean up the output folders ----
        if  [ "$clean" == "T" ]; then 
            touch ${path_gaps}fake.fasta
            touch ${path_log_step}fake.log

            rm -f ${path_gaps}*fasta
            rm -f ${path_log_step}*
        fi  

        # Run
        Rscript $INSTALLED_PATH/pangen/${script_gaps}.R \
                --path.chr ${path_chrom} \
                --path.aln ${path_alignment_ref} \
                --path.gaps  ${path_gaps} \
                --ref ${ref0}   \
                --accessions ${file_accessions} \
                --combinations ${file_combinations} \
                --cores ${cores} \
                --path.log ${path_log_step} --log.level ${log_level}

        # Done
        mark_step_done
    fi
    
    unset path_alignment_ref
    unset path_gaps
done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Blast regions between synteny blocks

with_level 1 pokaz_stage "Step ${step_num}. ${name_aln_gaps} between syntenic matches."
for ref0 in "${refs_all[@]}"; do  

    # Paths
    path_alignment_ref="$path_alignment${ref0}/"
    path_gaps=${path_blast}/gaps/${ref0}/
    mkdir -p "${path_gaps}db/"

    # Logs
    step_name="step${step_num}_synteny_04_blast_gaps_${ref0}"   # display only
    set_step_paths "synteny_04_blast_gaps_${ref0}"
    mkdir -p ${path_log_step}

    # Step start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # ---- Clean up the output folders ----
        if 
            [ "$clean" == "T" ]; then 
            touch ${path_gaps}db/fake.db
            touch ${path_gaps}fake_out.txt
            touch ${path_log_step}fake.log

            rm -f ${path_gaps}db/*
            rm -f ${path_gaps}*out.txt
            rm -f ${path_log_step}*
        fi  

        # Run BLAST for gaps
        $INSTALLED_PATH/pangen/synteny_04_blast_gaps${gaps_suffix}.sh \
                -path_gaps ${path_gaps} \
                -cores ${cores} \
                -log_path ${path_log_step} \
                -word_size ${w_size_gap} \
                -p_ident ${p_ident_gap}

        # Done
        mark_step_done
    fi

    unset path_alignment_ref
    unset path_gaps
done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Second round of alignments

with_level 1 pokaz_stage "Step ${step_num}. Alignment-2: Fill the gaps between synteny blocks."
for ref0 in "${refs_all[@]}"; do  
    
    # Paths
    path_alignment_ref="$path_alignment${ref0}/"
    path_gaps=${path_blast}/gaps/${ref0}/

    # Logs
    step_name="step${step_num}_synteny_05_full_${ref0}"   # display only
    set_step_paths "synteny_05_full_${ref0}"
    mkdir -p ${path_log_step}

    # Step start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # ---- Clean up the output folders ----
        if [ "$clean" == "T" ]; then 
            touch ${path_alignment_ref}fake_full.rds
            touch ${path_log_step}fake.log

            rm -f ${path_alignment_ref}*full.rds
            rm -f ${path_log_step}*
        fi  

        # Run the step
        Rscript $INSTALLED_PATH/pangen/${script_merge}.R  \
                --path.chr ${path_chrom}\
                --path.aln ${path_alignment_ref} \
                --path.gaps ${path_gaps}   \
                --ref ${ref0} \
                --accessions ${file_accessions} \
                --combinations ${file_combinations} \
                --cores ${cores} \
                --path.log ${path_log_step} \
                --log.level ${log_level}

        # Done
        mark_step_done
    fi

    unset path_alignment_ref
    unset path_gaps
done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Blast of gaps and major alignments are not needed anymore
if [ "$keep_inter" != "T" ]; then
    with_level 2 pokaz_message "Removing intermediate files."
    for ref0 in "${refs_all[@]}"; do
        remove_dir_if_exists "${path_blast}/gaps/${ref0}/"
        clean_dir_files "${path_alignment}${ref0}/" "*_maj.rds"
    done
    remove_dir_if_empty "${path_blast}/gaps"
    remove_dir_if_empty "${path_blast}"
fi

# Create a consensus
mkdir -p "${path_features_msa}"

with_level 1 pokaz_stage "Step ${step_num}. Combine reference-based alignments by chromosomes."
for ref0 in "${refs_all[@]}"; do  

    # Paths
    path_alignment_ref="$path_alignment${ref0}/"

    # Logs
    step_name="step${step_num}_comb_01_${ref0}"   # display only
    set_step_paths "comb_01_${ref0}"
    mkdir -p ${path_log_step}

    # Step start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        if [ "${mode_pangen}" == "${name_mode_msa}" ]; then
            with_level 2 pokaz_attention "Reference ${ref0}"
        fi

        # ---- Clean up the output folders ----
        if   [ "$clean" == "T" ]; then 
            touch ${path_features_msa}ref_fake_${ref0}_.h5
            touch ${path_log_step}fake.log

            rm -f ${path_features_msa}ref*${ref0}_.h5
            rm -f ${path_log_step}*
        fi  

        # Run the step
        Rscript $INSTALLED_PATH/pangen/comb_01_one_ref.R \
                --path.cons ${path_features_msa} \
                --path.aln ${path_alignment_ref} \
                --path.chr ${path_chrom} \
                --ref ${ref0}  \
                --accessions ${file_accessions} \
                --combinations ${file_combinations} \
                --cores ${cores} \
                --path.log ${path_log_step} \
                --log.level ${log_level}

        # Done
        mark_step_done
    fi
    unset path_alignment_ref
done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ====== REF mod ends here =======
if [ "${mode_pangen}" != "${name_mode_msa}" ]; then 
    with_level 1 pokaz_message "Pannagram's REFERENCE-based mode is done for reference ${ref0}."
    exit
fi

# ╔═══════════════════════════════════════════════════════════════════════════════════╗       ______
# ║                                                                                   ║      /|_||_\`.__
# ║                           Pangenome Alignment                                     ║     (   _    _ _\
# ║                                                                                   ║     =`-(_)--(_)-'
# ╚═══════════════════════════════════════════════════════════════════════════════════╝ 

with_level 1 pokaz_stage "Pangenome Alignment starts..."

# Run consensus for a pair of files
with_level 1 pokaz_stage "Step ${step_num}. Randomization of references.." 

mkdir -p "${path_inter_msa}"

flag_first=true

ref0=${refs_all[0]}
for ((i = 1; i < ${#refs_all[@]}; i++)); do
    ref1=${refs_all[i]}

    # Logs
    step_name="step${step_num}_comb_02_${ref0}_${ref1}"   # display only
    set_step_paths "comb_02_${ref0}_${ref1}"
    mkdir -p ${path_log_step}
        
    # Start
    if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

        with_level 2 pokaz_attention "Combine two references: ${ref0} and ${ref1}.."  # SHOULD BE INSIDE THE LOOP
        
        # ---- Clean up the output folders ----
        if [ "$clean" == "T" ]; then
            # The growing combined file lives in the intermediate folder:
            # it is rebuilt from scratch once, before the first pair
            if [ "$flag_first" == "true" ]; then
                touch ${path_inter_msa}comb_fake.h5
                rm -f ${path_inter_msa}comb*h5
                flag_first=false
            fi
            # Every pair has its own log folder
            touch ${path_log_step}fake.log
            rm -f ${path_log_step}*
        fi  

        Rscript $INSTALLED_PATH/pangen/comb_02_two_refs2.R \
                --path.features.msa ${path_features_msa} \
                --path.inter.msa ${path_inter_msa} \
                --accessions ${file_accessions} \
                --ref0 ${ref0} \
                --ref1 ${ref1} \
                --cores ${cores} \
                --path.log ${path_log_step} \
                --log.level ${log_level}

        mark_step_done
    fi

done

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Remain only the trustable positions
with_level 1 pokaz_stage "Step ${step_num}. Remain only the trustable syntenic positions.."

# Logs
step_name="step${step_num}_comb_03_cleanup"   # display only
set_step_paths "comb_03_cleanup"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if   [ "$clean" == "T" ]; then 
        touch ${path_features_msa}clean_fake.h5
        touch ${path_log_step}fake.log

        rm -f ${path_features_msa}clean*h5
        rm -f ${path_log_step}*
    fi  

    Rscript $INSTALLED_PATH/pangen/comb_03_cleanup.R \
            --path.features.msa ${path_features_msa} \
            --path.inter.msa ${path_inter_msa} \
            --accessions ${file_accessions} \
            --cores ${cores} \
            --path.log ${path_log_step} \
            --log.level ${log_level} 

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ---- Prepare breaks ---- 
with_level 1 pokaz_stage "Step ${step_num}. Prepare breakes for an additional alignment"

# Logs
step_name="step${step_num}_comb_04_prepare_breaks"   # display only
set_step_paths "comb_04_prepare_breaks"
mkdir -p ${path_log_step}

# The second call of this step keeps its own logs: both scripts use the
# checkpoint ledger inside their log directory, and a shared one would make each
# of them think the other's combinations are already done.
path_log_step_merge="${path_log}comb_04_prepare_breaks_merge/"
mkdir -p ${path_log_step_merge}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [ "$clean" == "T" ]; then 
        touch ${path_inter_msa}breaks_ws_fake.RData
        touch ${path_inter_msa}breaks_ws_pre_fake.RData
        touch ${path_log_step}fake.log
        touch ${path_log_step_merge}fake.log

        # Both the intermediate of the first call and the final file of the second
        rm -f ${path_inter_msa}breaks_ws_pre_*.RData
        rm -f ${path_inter_msa}breaks_ws_*.RData
        rm -f ${path_log_step}*
        rm -f ${path_log_step_merge}*
    fi  

    Rscript $INSTALLED_PATH/pangen/comb_04_prepare_breaks.R \
            --path.features.msa "${path_features_msa}" \
            --path.inter.msa "${path_inter_msa}" \
            --accessions ${file_accessions} \
            --cores "${cores}" \
            --path.log "${path_log_step}" \
            --log.level "${log_level}" \
            --max.len.gap "${max_len_gap}"

    # Breaks that were split apart although they hold the same sequence are put
    # back together here, before the sequences are cut out in the next step.
    # comb_04 can only compare lengths; this one compares the sequences, so it
    # catches the pairs whose two halves ended up with different lengths.
    # It reads breaks_ws_pre_*.RData from the call above and writes the final
    # breaks_ws_*.RData, which is what the next step reads.
    Rscript $INSTALLED_PATH/pangen/comb_04b_merge_by_seqs.R \
            --path.features.msa "${path_features_msa}" \
            --path.inter.msa "${path_inter_msa}" \
            --path.chromosomes "${path_chrom}" \
            --cores "${cores}" \
            --path.log "${path_log_step_merge}" \
            --log.level "${log_level}"

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ---- Prepare sequences ---- 
with_level 1 pokaz_stage "Step ${step_num}. Prepare sequences for alignments."

# Logs
step_name="step${step_num}_comb_05_prepare_seqs"   # display only
set_step_paths "comb_05_prepare_seqs"
mkdir -p ${path_log_step}

# Paths for MAFFT, common for the next code too
path_mafft_in="${path_mafft}in/"
path_mafft_out="${path_mafft}out/"
# if [ ! -d "$path_mafft_in" ]; then
#     mkdir -p "$path_mafft_in"
# fi
# if [ ! -d "$path_mafft_out" ]; then
#     mkdir -p "$path_mafft_out"
# fi

if [ ! -d "$path_inter_synteny" ]; then
    mkdir -p "$path_inter_synteny"
fi

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [ "$clean" == "T" ]; then 

        # Outputs and logs go together: the logs are the checkpoint ledger, so
        # keeping them would make the next run skip loci whose sequences are gone.
        clean_dir_files "${path_inter_synteny}" "*.txt"
        clean_dir_files "${path_inter_synteny}" "*.rds"
        clean_dir_content "${path_log_step}"
    fi  

    mkdir -p "${path_inter_synteny}"
    Rscript $INSTALLED_PATH/pangen/comb_05_prepare_seqs.R \
            --path.features.msa "${path_features_msa}" \
            --path.inter.msa "${path_inter_msa}" \
            --cores "${cores}" \
            --path.chromosomes "${path_chrom}" \
            --path.inter.synteny "${path_inter_synteny}" \
            --path.log "${path_log_step}" \
            --log.level "${log_level}" \
            --max.len.gap "${max_len_gap}"

    # Combine files with short and long into input files for the next steps
    for ((i=1; i<=nchr; i++)); do

        # No files of a type is not an error: its list stays empty
        ls "${path_inter_synteny}"*"short_${i}_${i}.txt" > "${path_inter_msa}loci_short_${i}_${i}.txt" 2>/dev/null || true
        ls "${path_inter_synteny}"*"large_${i}_${i}.txt" > "${path_inter_msa}loci_large_${i}_${i}.txt" 2>/dev/null || true
    done

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ==============================
# Align SHORT sequences.
# ==============================
with_level 1 pokaz_stage "Step ${step_num}. Align SHORT sequences."

step_name="step${step_num}_comb_06_short"   # display only
set_step_paths "comb_06_short"
mkdir -p ${path_log_step}

if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # Clean up the logs AND the output folders. The outputs have to go as well:
    # locus numbering is derived from the breaks, which comb_04 recomputes on
    # every run, so a rerun writes a different set of locus_*.fasta names and
    # the leftovers of the previous run would silently join the combining step.
    # The logs are the checkpoint ledger, so they must go together with the data:
    # keeping them would make the next run skip work whose output no longer exists.
    if [ "$clean" == "T" ]; then
        clean_dir_content "${path_log_step}"
        for ((i=1; i<=nchr; i++)); do
            remove_dir_if_exists "${path_inter_synteny}short_${i}_${i}/"
        done
    fi

    for ((i=1; i<=nchr; i++)); do
        log_chromosome=${path_log_step}chr_${i}_short.log
        if [ -f "$log_chromosome" ] && grep -q "^Done$" "$log_chromosome"; then
            continue
        fi

        path_inter_synteny_short="${path_inter_synteny}short_${i}_${i}/"
        mkdir -p "${path_inter_synteny_short}"

        path_log_step_chr="${path_log_step}chromosome_${i}/"
        mkdir -p "${path_log_step_chr}"

        # No short breaks on this chromosome: comb_05 wrote no files, nothing to align
        if [ ! -s "${path_inter_msa}loci_short_${i}_${i}.txt" ]; then
            with_level 2 pokaz_message "Chromosome ${i}: no short loci"
            echo "Done" >> "$log_chromosome"
            continue
        fi

        check_listed_files "${path_inter_msa}loci_short_${i}_${i}.txt" "sequence"

        "${INSTALLED_PATH}/pangen/comb_06_align.py" \
            --inputs-list "${path_inter_msa}loci_short_${i}_${i}.txt" \
            --outdir "${path_inter_synteny_short}" \
            --threads ${cores} \
            --path.log "${path_log_step_chr}" \
            --log.level ${log_level}

        echo "Done" >> "$log_chromosome"
    done

    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ==============================
# Align LONG sequences.
# ==============================
# One run of Boundary D (inst/msa_heuristics) per locus, no MAFFT. Its results go
# to their own folder, large_*_heur/: the large_*_aln/ of the MAFFT runs held
# locus_*_aligned.fasta files, which comb_09 would prefer to the new ones.
with_level 1 pokaz_stage "Step ${step_num}. Align LONG sequences."

step_name="step${step_num}_comb_07_msa_heuristics"   # display only
set_step_paths "comb_07_msa_heuristics"
mkdir -p ${path_log_step}

if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # Clean up the logs AND the output folders, for the same reason as in the
    # SHORT step above. Without -cleanup the loci aligned before an interruption
    # are kept: comb_07_msa_heuristics.py aligns only the missing ones.
    if [ "$clean" == "T" ]; then
        clean_dir_content "${path_log_step}"
        for ((i=1; i<=nchr; i++)); do
            remove_dir_if_exists "${path_inter_synteny}large_${i}_${i}_heur/"
        done
    fi

    for ((i=1; i<=nchr; i++)); do
        log_chromosome=${path_log_step}chr_${i}_large.log
        if [ -f "$log_chromosome" ] && grep -q "^Done$" "$log_chromosome"; then
            continue
        fi

        path_inter_synteny_large="${path_inter_synteny}large_${i}_${i}_heur/"
        mkdir -p "${path_inter_synteny_large}"

        path_log_step_chr="${path_log_step}chromosome_${i}/"
        mkdir -p "${path_log_step_chr}"

        # No long breaks on this chromosome: comb_05 wrote no files, nothing to align
        if [ ! -s "${path_inter_msa}loci_large_${i}_${i}.txt" ]; then
            with_level 2 pokaz_message "Chromosome ${i}: no long loci"
            echo "Done" >> "$log_chromosome"
            continue
        fi

        check_listed_files "${path_inter_msa}loci_large_${i}_${i}.txt" "sequence"

        if ! "${INSTALLED_PATH}/pangen/comb_07_msa_heuristics.py" \
            --inputs-list "${path_inter_msa}loci_large_${i}_${i}.txt" \
            --outdir "${path_inter_synteny_large}" \
            --threads ${cores} \
            --uppercase \
            --strip-spaces \
            --path.log "${path_log_step_chr}" \
            --log.level ${log_level}; then
            pokaz_error "Error: long loci of chromosome ${i} were not aligned, see ${path_log_step_chr}"
            exit 1
        fi

        echo "Done" >> "$log_chromosome"

    done

    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# ---- Long alignments into genome files ----

with_level 1 pokaz_stage "Step ${step_num}. Combine long alignments by genome files."

# Logs
step_name="step${step_num}_comb_09_combine"   # display only
set_step_paths "comb_09_combine"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    # NOTE: this step writes per-genome combined alignments into large_<i>_<i>/,
    # NOT the pan*.h5 (those belong to the next step).
    # The log folder holds per-chromosome subdirectories, so it needs a recursive
    # removal: plain `rm -f "${path_log_step}"*` exits with 1 on them and the
    # error trap then kills the whole run right before the step starts.
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        clean_dir_content "${path_log_step}"
        for ((i=1; i<=nchr; i++)); do
            remove_dir_if_exists "${path_inter_synteny}large_${i}_${i}/"
        done
        rm -f "${step_file}.heur-reset"
    fi

    for ((i=1; i<=nchr; i++)); do

        log_chromosome=${path_log_step}chr_${i}_large.log
        if [ -f "$log_chromosome" ] && grep -q "^Done$" "$log_chromosome"; then
            continue
        fi

        path_inter_synteny_large="${path_inter_synteny}large_${i}_${i}_heur/"
        path_inter_synteny_large_aln="${path_inter_synteny}large_${i}_${i}/"

        path_log_step_chr="${path_log_step}chromosome_${i}/"
        mkdir -p "${path_log_step_chr}"

        # No long breaks on this chromosome: nothing to combine
        if [ ! -s "${path_inter_msa}loci_large_${i}_${i}.txt" ]; then
            echo "Done" >> "$log_chromosome"
            continue
        fi

        "${INSTALLED_PATH}/pangen/comb_09_mafft_combine.py"   \
        -i "${path_inter_msa}loci_large_${i}_${i}.txt" \
          -d ${path_inter_synteny_large} \
           -o ${path_inter_synteny_large_aln} \
           -b 1000 \
           --path.log "${path_log_step_chr}" \
           --log.level ${log_level}

        echo "Done" >> "$log_chromosome"
   done

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh



# ---- Combine all together ----

with_level 1 pokaz_stage "Step ${step_num}. Combine all alignments together into the final one."

# Logs
step_name="step${step_num}_comb_10_final"   # display only
set_step_paths "comb_10_final"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_features_msa}pan_fake.h5
        touch ${path_log_step}fake.log

        rm -f ${path_features_msa}pan*h5
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_10_final_aln.R  \
            --cores ${cores} \
            --path.features.msa "${path_features_msa}" \
            --path.inter.msa "${path_inter_msa}" \
            --path.inter.synteny "${path_inter_synteny}"\
            --accessions ${file_accessions} \
            --path.log ${path_log_step} \
            --log.level ${log_level}

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Sequences and alignments between the synteny blocks are not needed anymore
if [ "$keep_inter" != "T" ]; then
    with_level 2 pokaz_message "Removing intermediate files."
    remove_dir_if_exists "${path_inter_synteny}"
fi

# # Add synteny positions which were lost

# with_level 1 pokaz_stage "Step ${step_num}. Add synteny positions which were lost."

# # Paths
# mkdir -p "$path_extra"

# # Logs
# step_name="step${step_num}_comb_10_final"
# step_file="${path_log}${step_name}_done"
# path_log_step="${path_log}${step_name}/"
# mkdir -p ${path_log_step}

# # Start
# if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

#     # ---- Clean up the output folders ----
#     if   [ "$clean" == "T" ]; then 
#         touch ${path_cons}aln_fake_h5
#         touch ${path_log_step}fake.log

#         rm -f ${path_cons}aln*h5
#         rm -f ${path_log_step}*
#     fi  

#     Rscript $INSTALLED_PATH/pangen/comb_08_insert_back.R  \
#             --cores ${cores} \
#             --path.cons ${path_cons} \
#             --path.log ${path_log_step} \
#             --log.level ${log_level}

#     # Done
#     touch "${step_file}"
# fi

# source $INSTALLED_PATH/utils/chunk_step_done.sh


# EXTRA STEPS
if [[ "$extra_steps" == "F" ]]; then

# ----------------------------------------------
# Translocation check

flag_chrom_new="F"
if [ "$no_trans" != "T" ]; then

with_level 1 pokaz_stage "Step ${step_num}. Translocation check."

# Logs
step_name="step${step_num}_comb_14_trans_pan"   # display only
set_step_paths "comb_14_trans_pan"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_features_msa}trans_fake.h5
        touch ${path_log_step}fake.log

        rm -f ${path_features_msa}trans_*.h5
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    # Chromosomes could be removed with intermediate files: extract them again
    flag_chrom_new="F"
    while IFS= read -r acc || [ -n "$acc" ]; do
        if [ ! -f "${path_chrom}${acc}_chr1.fasta" ]; then
            flag_chrom_new="T"
        fi
    done < "${file_accessions}"

    if [ "$flag_chrom_new" == "T" ]; then
        with_level 2 pokaz_message "Chromosomes are not found, they are extracted again."
        mkdir -p ${path_chrom}
        bash $INSTALLED_PATH/pangen/query_01_to_chr.sh --path.in ${path_in} --path.out ${path_chrom} \
                --cores ${cores}  \
                --n.chr ${nchr}  \
                --accessions ${file_accessions} \
                --path.log ${path_log_step} \
                --log.level ${log_level} \
                --f.chr.anal ${flag_chr_anal}
    fi

    Rscript $INSTALLED_PATH/pangen/comb_14_trans_check.R  \
            --cores ${cores} \
            --path.cons ${path_features_msa} \
            --path.chromosomes ${path_chrom} \
            --path.suspect ${path_suspect} \
            --path.work "${path_inter}trans/" \
            --path.out ${path_features} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --aln.type.in 'pan'

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# BLAST results are not needed anymore
if [ "$keep_inter" != "T" ]; then
    with_level 2 pokaz_message "Removing intermediate files."
    remove_dir_if_exists "${path_inter}trans/"
    if [ "$flag_chrom_new" == "T" ]; then
        rm -f ${path_chrom}*fasta
        rm -f ${path_chrom}*txt
    fi
fi

fi

    with_level 1 pokaz_message "Script completed successfully"
    exit 0
fi

with_level 2 pokaz_attention "Extra steps are running.."

# Get sequences of extra long fragments - 1

with_level 1 pokaz_stage "Step ${step_num}. Get sequences of extra long fragments - 1."

# Paths
mkdir -p "$path_extra"
path_extra_long="${path_extra}long/"
mkdir -p "$path_extra_long"

# Logs
step_name="step${step_num}_comb_11_extra1"   # display only
set_step_paths "comb_11_extra1"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_extra_long}fake
        touch ${path_log_step}fake.log

        clean_dir_content "${path_extra_long}"
        # find ${path_extra_long} -exec rm -rf {} +
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_11_extra_seqs2.R  \
            --cores ${cores} \
            --path.chromosomes "${path_chrom}" \
            --path.extra ${path_extra_long} \
            --path.cons ${path_features_msa} \
            --path.log ${path_log_step} \
            --log.level ${log_level}  \
            --len.cutoff 25000 \
            --aln.type.in 'pan'

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Align extra long fragments - 1
with_level 1 pokaz_stage "Step ${step_num}. Align extra long fragments - 1."

# Logs
step_name="step${step_num}_comb_12_extra1"   # display only
set_step_paths "comb_12_extra1"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_extra_long}fake_out.RData
        touch ${path_extra_long}fake_len.RData
        touch ${path_log_step}fake.log

        clean_dir_files "${path_extra_long}" "*out.RData"
        clean_dir_files "${path_extra_long}" "*len.RData"
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_12_extra_seqs_aln.R  \
            --cores ${cores} \
            --path.chromosomes "${path_chrom}" \
            --path.extra ${path_extra_long} \
            --path.cons ${path_features_msa} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --aln.type.in 'pan' \
            --extra.aligner ${extra_aligner}

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Insert extra long fragments - 1

with_level 1 pokaz_stage "Step ${step_num}. Insert extra long fragments - 1."

# Logs
step_name="step${step_num}_comb_13_extra1"   # display only
set_step_paths "comb_13_extra1"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_features_msa}extra1_out.h5
        touch ${path_log_step}fake.log

        clean_dir_files "${path_features_msa}" "extra1*.h5"
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_13_fill_aln.R  \
            --cores ${cores} \
            --path.extra ${path_extra_long} \
            --path.cons ${path_features_msa} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --aln.type.in 'pan'

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# Get sequences of extra long fragments - 2
with_level 1 pokaz_stage "Step ${step_num}. Get sequences of extra long fragments - 2."

# Paths
path_extra_long2="${path_extra}long2/"
mkdir -p "$path_extra_long2"

# Logs
step_name="step${step_num}_comb_11_extra2"   # display only
set_step_paths "comb_11_extra2"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_extra_long2}fake
        touch ${path_log_step}fake.log

        clean_dir_content "${path_extra_long2}"
        # find ${path_extra_long2} -exec rm -rf {} +
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_11_extra_seqs2.R  \
            --cores ${cores} \
            --path.chromosomes "${path_chrom}" \
            --path.extra ${path_extra_long2} \
            --path.cons ${path_features_msa} \
            --path.log ${path_log_step} \
            --log.level ${log_level}  \
            --len.cutoff 50000 \
            --aln.type.in 'extra1'

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh



# ----------------------------------------------
# Align extra long fragments - 2

with_level 1 pokaz_stage "Step ${step_num}. Align extra long fragments - 2."

# Logs
step_name="step${step_num}_comb_12_extra2"   # display only
set_step_paths "comb_12_extra2"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_extra_long2}fake_out.RData
        touch ${path_extra_long2}fake_len.RData
        touch ${path_log_step}fake.log

        clean_dir_files "${path_extra_long2}" "*out.RData"
        clean_dir_files "${path_extra_long2}" "*len.RData"
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_12_extra_seqs_aln.R  \
            --cores ${cores} \
            --path.chromosomes "${path_chrom}" \
            --path.extra ${path_extra_long2} \
            --path.cons ${path_features_msa} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --aln.type.in 'extra1' \
            --extra.aligner ${extra_aligner}

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh


# ----------------------------------------------
# Insert extra long fragments - 2

with_level 1 pokaz_stage "Step ${step_num}. Insert extra long fragments - 2."

# Logs
step_name="step${step_num}_comb_13_extra2"   # display only
set_step_paths "comb_13_extra2"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_features_msa}extra2_out.h5
        touch ${path_log_step}fake.log

        clean_dir_files "${path_features_msa}" "extra2*.h5"
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    Rscript $INSTALLED_PATH/pangen/comb_13_fill_aln.R  \
            --cores ${cores} \
            --path.extra ${path_extra_long2} \
            --path.cons ${path_features_msa} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --aln.type.in 'extra1' \
            --aln.type.out 'extra2'

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# # Get synteny blocks

# with_level 1 pokaz_stage "Step ${step_num}. Get synteny blocks."

# # Logs
# step_name="step${step_num}_analys_01_blocks"
# step_file="${path_log}${step_name}_done"
# path_log_step="${path_log}${step_name}/"
# mkdir -p ${path_log_step}

# # Start
# if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

#     Rscript $INSTALLED_PATH/analys/analys_01_blocks.R \
#             --path.cons ${path_cons} \
#             --cores ${cores}
#     # Done
#     touch "${step_file}"
# fi

# source $INSTALLED_PATH/utils/chunk_step_done.sh


# ----------------------------------------------
# Translocation check - 2

if [ "$no_trans" != "T" ]; then

with_level 1 pokaz_stage "Step ${step_num}. Translocation check - 2."

# Logs
step_name="step${step_num}_comb_14_trans_extra2"   # display only
set_step_paths "comb_14_trans_extra2"
mkdir -p ${path_log_step}

# Start
if [ "${step_num}" -ge "${step_start}" ] || [ ! -f ${step_file} ]; then

    # ---- Clean up the output folders ----
    if [[ $clean == T || -f ${step_file}.heur-reset ]]; then
        touch ${path_features_msa}trans_fake.h5
        touch ${path_log_step}fake.log

        rm -f ${path_features_msa}trans_*.h5
        rm -f ${path_log_step}*
        rm -f "${step_file}.heur-reset"
    fi

    # Chromosomes could be removed with intermediate files: extract them again
    flag_chrom_new="F"
    while IFS= read -r acc || [ -n "$acc" ]; do
        if [ ! -f "${path_chrom}${acc}_chr1.fasta" ]; then
            flag_chrom_new="T"
        fi
    done < "${file_accessions}"

    if [ "$flag_chrom_new" == "T" ]; then
        with_level 2 pokaz_message "Chromosomes are not found, they are extracted again."
        mkdir -p ${path_chrom}
        bash $INSTALLED_PATH/pangen/query_01_to_chr.sh --path.in ${path_in} --path.out ${path_chrom} \
                --cores ${cores}  \
                --n.chr ${nchr}  \
                --accessions ${file_accessions} \
                --path.log ${path_log_step} \
                --log.level ${log_level} \
                --f.chr.anal ${flag_chr_anal}
    fi

    Rscript $INSTALLED_PATH/pangen/comb_14_trans_check.R  \
            --cores ${cores} \
            --path.cons ${path_features_msa} \
            --path.chromosomes ${path_chrom} \
            --path.suspect ${path_suspect} \
            --path.work "${path_inter}trans/" \
            --path.out ${path_features} \
            --path.log ${path_log_step} \
            --log.level ${log_level} \
            --aln.type.in 'extra2'

    # Done
    mark_step_done
fi

source $INSTALLED_PATH/utils/chunk_step_done.sh

# BLAST results are not needed anymore
if [ "$keep_inter" != "T" ]; then
    with_level 2 pokaz_message "Removing intermediate files."
    remove_dir_if_exists "${path_inter}trans/"
    if [ "$flag_chrom_new" == "T" ]; then
        rm -f ${path_chrom}*fasta
        rm -f ${path_chrom}*txt
    fi
fi

fi

with_level 1 pokaz_message "Script completed successfully"
