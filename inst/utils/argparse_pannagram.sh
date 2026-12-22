#!/bin/bash

if [ $# -eq 0 ]; then
    pokaz_error "No arguments provided!"
    help_in_box
    exit 0
fi

# Initialize variables
mode_pre="F"
mode_ref="F"
mode_msa="F"
clean="F"
one_step="F"
no_plot="F"
no_trans="F"
purge_reps="T"
keep_inter="F"
extra_steps="F"
unrecognized_options=()
step_start=0
step_end=100

# Required parameters
required_params=()

# Process command-line arguments
cmdline="$(basename "$0") $@"
while [ $# -gt 0 ]; do
    case "$1" in
        -h|-help )       print_usage_detailed; print_examples; exit 0 ;;
        
        # Required parameters
        -path_out|-path_proj|-path_project) path_project="$2"; shift 2; required_params+=("path_project") ;;
        -path_in| -path_genomes)                 path_in="$2"; shift 2; required_params+=("path_in") ;; # path with all genomes in fasta format

        -s|-stage|-step) step_start="$2";   shift 2 ;; # first stage to run from, when the stage is not provided - the last interrupted stage withh be re-run
        -e|-end)         step_end="$2";     shift 2 ;;   # last stage to run to
        -log)            log_level="$2";    shift 2 ;;
        -cores)          cores="$2";        shift 2 ;;
        -clean|-cleanup) clean="T";         shift 1 ;;
        -one_step | -1s) one_step="T";      shift 1 ;;
        -no_plot|-noplot) no_plot="T";      shift 1 ;; # skip the synteny plotting step (numbering is preserved)
        -keep_inter|-keep_intermediate) keep_inter="T"; shift 1 ;;
        -no_trans)       no_trans="T";      shift 1 ;; # pannagram_n: skip the translocation check
        -fastga)                                       # pannagram_n: FastGA on whole genomes (default)
            if [ "$flag_n" != "T" ]; then
                pokaz_error "Option -fastga works only in pannagram_n"
                exit 1
            fi
            PANNAGRAM_ALIGNER="fastga_whole"; shift 1 ;;
        -blast)                                        # pannagram_n: BLAST of parts instead of FastGA
            if [ "$flag_n" != "T" ]; then
                pokaz_error "Option -blast works only in pannagram_n"
                exit 1
            fi
            PANNAGRAM_ALIGNER="blast"; shift 1 ;;
        
        
        # REF-based
        -pre)            mode_pre="T";                shift 1 ;; # shitch to the preliminary mode
        -ref)            ref_name="$2"; mode_ref="T"; shift 2 ;; # name of the reference genome
        -path_ref)       path_ref="$2";               shift 2 ;; # dont provide if it's the same folder as the path with query genomes
        
        # MSA
        -refs)           ref_set="$2"; mode_msa="T"; shift 2 ;;
        -nref)           ref_num="$2"; mode_msa="T"; shift 2 ;;
        
        # Number of chromosomes
        -nchr)           nchr="$2";     shift 2 ;;    # in every genome
        -nchr_ref)       nchr_ref="$2"; shift 2 ;;    # in reference genome

        -part_len)       part_len="$2";    shift 2 ;; # fragments to which each chromosome should be cut, has a default value 1000
        -word_size)      w_size="$2";      shift 2 ;; # blastn word_size for STEP 3 part-vs-reference search, default 28
        -word_size_gap)  w_size_gap="$2";  shift 2 ;; # blastn word_size for STEP 7 gaps blast, default 15
        -p_ident)        p_ident="$2";     shift 2 ;; # percent of identity
        -p_ident_gap)    p_ident_gap="$2"; shift 2 ;; # percent of identity of gaps
        -max_len_gap)    max_len_gap="$2"; shift 2 ;; # Max length that can be aligned with MAFFT
        -extra_aligner)  extra_aligner="$2"; shift 2 ;; # pannagram_n: aligner of the extra long fragments, D or Dplus

        -one2one)        one2one="T"; shift 1 ;;                 # do compare chroms one-to-one (default in REF and MSA modes)
        -all2all)        one2one="F"; shift 1 ;;                 # do compare chroms all-to-all (default in PRE mode)
        -incl_reps |-include_repeats) purge_reps="F"; shift 1 ;; # keep repeats
        -purge_repeats | -purge_reps)  
            pokaz_attention "Option -purge_repeats/-purge_reps is deprecated. Repeats are filtered by default now. Use -include_repeats if you do NOT want to filter repeats."  
            exit 1 
            ;; 
        -rev )           flag_rev="T"; shift 1 ;;                # reverse parts
        -orf )           flag_orf="T"; shift 1 ;;                # run ORF finder
        -purge_contigs)  pokaz_attention "Option -purge_contigs is deprecated and does nothing: it is removed from the chromosome-splitting step."; shift 1 ;;
        -accessions)     acc_file="$2"; shift 2 ;;               # accessions file to analyze
        -combinations)   comb_file="$2"; shift 2 ;;              # chromosomal combinations tsv file to analyze: first column - query, second column - reference(base)
        -extra)          extra_steps="T"; shift 1 ;;             # perform extra steps
        *)               unrecognized_options+=("$1"); shift 1 ;;
    esac
done

# Validate required parameters
for param in "${required_params[@]}"; do
    if [[ -z "${!param}" ]]; then
        pokaz_error "Error: Required parameter -$param is missing!"
        help_in_box
        exit 1
    fi
done

# Handle unrecognized options
if [[ ${#unrecognized_options[@]} -gt 0 ]]; then
    pokaz_error "Unrecognized options: ${unrecognized_options[*]}"
    pokaz_attention "!!! Please check your command: ${cmdline}"
    help_in_box
    exit 1
fi

# Validate one2one/all2all conflict


# Determine mode_pangen
name_mode_pre='PRE'
name_mode_ref='REF'
name_mode_msa='MSA'

if [[ "$mode_pre" = "T" && "$mode_ref" = "F" ]]; then
    pokaz_error "Invalid parameter combination: -ref must be specified when using -pre mode"
    exit 1
fi

if [[ "$mode_pre" = "F" && "$mode_ref" = "F"  && -z "$path_ref" ]]; then
    mode_pangen="$name_mode_msa"
elif [[ "$mode_pre" = "T" && "$mode_ref" = "T" && "$mode_msa" = "F" ]]; then
    mode_pangen="$name_mode_pre"
elif [[ "$mode_ref" = "T" && "$mode_pre" = "F" && "$mode_msa" = "F" ]]; then
    mode_pangen="$name_mode_ref"
else
    pokaz_error "Invalid parameter combination for mode_pangen"
    exit 1
fi

# Validate one2one/all2all
if [[ -n "$one2one" && "$one2one" != "T" && "$one2one" != "F" ]]; then
    pokaz_error "Error: -one2one must be 'T' or 'F'"
    exit 1
elif [[ -z "$one2one" ]]; then
    # Parameters -all2all and -one2one should be taken with default values
    if [[ "$mode_pangen" == "$name_mode_pre" ]]; then
        one2one="F"
    else
        one2one="T"
    fi
fi

# Paths

path_in=$(add_symbol_if_missing "$path_in" "/")
path_project=$(add_symbol_if_missing "$path_project" "/")

path_ref="${path_ref:-${path_in}}"
path_ref=$(add_symbol_if_missing "$path_ref" "/")
