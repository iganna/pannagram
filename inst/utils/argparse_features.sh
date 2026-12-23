#!/bin/bash

if [ $# -eq 0 ]; then
    pokaz_error "No arguments provided!"
    help_in_box
    exit 0
fi

aln_type=''
ref_pref=''
run_blocks=false
run_seq=false
run_snp=false
run_snp_pi=false
run_seq_snp=false
snp_singer="F"
run_gfa=false
run_sv_call=false
run_sv_sim=false
run_sv_sim_prot=false
run_sv_graph=false
run_sv_giant_nest=false
# run_sv_te_order=false
run_sv_cons=false
run_annogroup=false
run_sv_orf=false
run_inv=false
run_inv_plot=false
plot_families="F"
acc_snp=""

required_params=()

cmdline="$(basename "$0") $@"
while [ $# -gt 0 ]; do
    case "$1" in
        -h|-help|--help) print_usage;                                          exit 0  ;;
        -cores)   cores="$2";                                           shift 2 ;;
        -log)     log_level="$2";                                       shift 2 ;;
        -path_in|-path_proj|-path_project) path_project="$2"; required_params+=("path_project");shift 2 ;;
        -ref)             ref_pref="$2";                                    shift 2 ;;
        -blocks| -synteny)          run_blocks=true;                                  shift 1 ;;
        -seq|-consensus)  run_seq=true;                                     shift 1 ;;
        -snp)             run_snp=true;                                     shift 1 ;;
        -snp_acc)         acc_snp="$2";                                     shift 2 ;;
        -snp_pi)          run_snp_pi=true;                                  shift 1 ;;
        -seq_snp)         run_seq_snp=true;                                 shift 1 ;;
        -snp_singer)      snp_singer="T";                                   shift 1 ;;
        -gfa)             run_gfa=true;                                     shift 1 ;;
        -gfa_sim)         gfa_sim="$2";                                     shift 2 ;;
        -gfa_len)         gfa_len="$2";                                     shift 2 ;;
        -sv)              run_sv_call=true;                                 shift 1 ;;
        -sv_giant)        sv_giant_len="$2";                                shift 2 ;;
        -sv_sim)          run_sv_sim=true;      set_file="$2";              shift 2 ;;
        -sv_sim_prot)     run_sv_sim_prot=true; set_file_prot="$2";         shift 2 ;;
        -sv_orf)          run_sv_orf=true;                                  shift 1 ;;
        -sv_graph | \
        -sv_families | -sv_family)      run_sv_graph=true;                  shift 1 ;;
        -sv_giant_nest)   run_sv_giant_nest=true;                           shift 1 ;;
        # -sv_te_order | -sv_te)        run_sv_te_order=true;               shift 1 ;;
        -sv_cons)         run_sv_cons=true;                                 shift 1 ;;
        -sv_cons_target)  sv_cons_target="$2";                              shift 2 ;;
        -plot_families)                 plot_families="T";                  shift 1 ;;
        -sim | -similarity)             similarity_value="$2";              shift 2 ;;
        -cov | -coverage)               coverage_value="$2";                shift 2 ;;
        -sv_acc)          acc_anal="$2";                                    shift 2 ;;
        -annogroup)       run_annogroup=true;   path_annot="$2";            shift 2 ;;
        -annot_chr)       annot_s_chr="$2";                                 shift 2 ;;
        -annot_feature)   annot_feature="$2";                               shift 2 ;;
        -annot_snap)      annot_snap="--snap";                              shift 1 ;;
        -inv)             run_inv=true;                                     shift 1 ;;
        -inv_len)         inv_len="$2";                                     shift 2 ;;
        -inv_plot)        run_inv_plot=true;                                shift 1 ;;
        -aln_type)        aln_type="$2";                                    shift 2 ;;
        * ) pokaz_error "Unknown parameter: $1"; 
            pokaz_attention "!!! Please check your command: ${cmdline}";
            help_in_box; exit 1;;
    esac
done

# Validate required parameters
for param in "${required_params[@]}"; do
    if [[ -z "${!param}" ]]; then
        pokaz_error "Error: -$param is required"
        help_in_box
        exit 1
    fi
done

if ! $run_blocks && \
   ! $run_seq && \
   ! $run_snp && \
   ! $run_snp_pi && \
   ! $run_seq_snp && \
   ! $run_gfa && \
   ! $run_sv_call && \
   ! $run_sv_sim && \
   ! $run_sv_sim_prot && \
   ! $run_sv_graph && \
   ! $run_sv_giant_nest && \
   ! $run_sv_cons && \
   ! $run_annogroup && \
   ! $run_inv && \
   ! $run_inv_plot && \
   ! $run_sv_orf; then
    pokaz_error "Warning: no features were provided for analysis." >&2
    exit 0
fi

# if [[ "$run_snp_pi" == true && "$run_snp" == false ]]; then
#     pokaz_error "Error: -snp_pi won't run unless -snp flag is used"
#     exit 1
# fi

cores="${cores:-1}"
acc_anal="${acc_anal:-NULL}"
sv_giant_len="${sv_giant_len:-0}"
inv_len="${inv_len:-1000}"
gfa_sim="${gfa_sim:-70}"
gfa_len="${gfa_len:-50}"
sv_cons_target="${sv_cons_target:-pan}"
annot_s_chr="${annot_s_chr:-_Chr}"
annot_feature="${annot_feature:-all}"
annot_snap="${annot_snap:-}"

if [[ "$sv_cons_target" != "pan" && "$sv_cons_target" != "genomes" ]]; then
    pokaz_error "Error: -sv_cons_target should be pan or genomes, not '$sv_cons_target'"
    exit 1
fi

path_project=$(add_symbol_if_missing "$path_project" "/")


# SVs of a reference-based alignment have the reference in their file names (seq_sv_large_<REF>.fasta)
# and no GFFs: the steps after the SV calling work only with the pangenome coordinates
if [ -n "$ref_pref" ] && { $run_sv_sim || $run_sv_sim_prot || $run_sv_orf || \
                           $run_sv_graph || $run_sv_giant_nest || $run_sv_cons; }; then
    pokaz_error "Error: -sv_sim, -sv_sim_prot, -sv_orf, -sv_families, -sv_giant_nest and -sv_cons work only without -ref"
    exit 1
fi

if [ -z "$ref_pref" ]; then

    # Setup the alignment type
    if [ -z "$aln_type" ]; then
      aln_type="pan"  # Default
    fi

    ref_pref="NULL"
else
    # Setup the alignment type
    if [ -z "$aln_type" ]; then
      aln_type="ref"  # Default
    fi

    if [[ -z "$aln_type" || "$aln_type" == "ref" ]]; then
      aln_type="ref"
    else
      pokaz_error "Error: aln_type is set to '$aln_type', but should be ref"
      exit 1
    fi
fi

# Default values of Similarity and Coverage

if [ -z "${similarity_value}" ]; then
    similarity_value=85
fi

if [ -z "$coverage_value" ]; then
    coverage_value="$similarity_value"
fi


