#!/bin/bash

# features -- features of the alignments stored in the INTERVAL format
# produced by `pannagram` (see utils/interval_func.R).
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

source "$INSTALLED_PATH/utils/chunk_error_control.sh"
source "$INSTALLED_PATH/utils/utils_bash.sh"
source "$INSTALLED_PATH/utils/help_features.sh"
source "$INSTALLED_PATH/utils/argparse_features.sh" "$@"
source "$INSTALLED_PATH/utils/chunk_paths.sh" # requires path_project variable

check_dir ${path_project}

mkdir -p ${path_log}

# LOGS
log_level=${log_level:-1}  # Set the default value to 'steps'

if ! [[ "$log_level" =~ ^[0-3]$ ]]; then
    pokaz_error "Error: log_level must be a number between 0 and 3."
    help_in_box
    exit 1
fi

# File with steps logs
file_log="${path_log}features.log"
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

# Output of an external tool: on the screen and into the log file, or only into the log file
run_with_level() {
    local log_level_command=$1
    shift 1

    if [ "${log_level_command}" -le "${log_level}" ]; then
        ( set -o pipefail; "$@" 2>&1 | tee -a "$file_log" )
    else
        "$@" >> "$file_log" 2>&1 || { pokaz_error "Error: $1 has failed, see ${file_log}"; return 1; }
    fi
}

# General alignment processing
if [ "$run_blocks" = true ]; then # -blocks
    with_level 1 pokaz_stage "Get synteny blocks."

    # check_dir "$path_inter_msa"    || exit 1
    check_dir "$path_features_msa" || exit 1

    mkdir -p "${path_inter_msa}"
    mkdir -p ${path_plots_synteny}

    # Logs
    path_log_step="${path_log}synteny/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/analys_01_blocks3.R \
        --path.project ${path_project} \
        --path.inter.msa ${path_inter_msa} \
        --path.features.msa ${path_features_msa} \
        --path.figures ${path_plots_synteny} \
        --cores ${cores} \
        --ref  ${ref_pref} \
        --aln.type ${aln_type} \
        --path.log ${path_log_step} \
        --log.level ${log_level}
        
    with_level 2 pokaz_message "Step -synteny is done!"
fi


if [ "$run_seq" = true ]; then # -seq
    with_level 1 pokaz_stage "Get consensus sequences."

    check_dir "$path_features_msa" || exit 1
    check_dir "$path_chrom"        || exit 1

    mkdir -p $path_seq
    # Logs
    path_log_step="${path_log}consensus/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/analys_02_seq_cons.R \
        --path.features.msa ${path_features_msa} \
        --ref  ${ref_pref} \
        --path.chr ${path_chrom} \
        --path.seq ${path_seq} \
        --aln.type ${aln_type} \
        --cores ${cores} \
        --path.log ${path_log_step} \
        --log.level ${log_level}
    
    with_level 2 pokaz_message "Step -consensus is done!"
fi


# Consensus and SNPs in one pass
if [ "$run_seq_snp" = true ]; then # -seq_snp
    with_level 1 pokaz_stage "Get consensus sequences and SNPs."

    check_dir "$path_features_msa" || exit 1
    check_dir "$path_chrom"        || exit 1

    mkdir -p $path_seq
    mkdir -p $path_snp

    if [[ -n "$acc_snp" ]]; then
        acc_arg="--acc $acc_snp"
    fi

    # Logs
    path_log_step="${path_log}seq_snp/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/analys_02_seq_snp.R \
        --path.features.msa ${path_features_msa} \
        --ref  ${ref_pref} \
        --path.chr ${path_chrom} \
        --path.seq ${path_seq} \
        --path.snp ${path_snp} \
        --path.tmp "${path_inter}seq_snp/" \
        --aln.type ${aln_type} \
        --singer ${snp_singer} \
        --cores ${cores} \
        --path.log ${path_log_step} \
        --log.level ${log_level} \
        $acc_arg

    with_level 2 pokaz_message "Step -seq_snp is done!"
fi


# Pangenome graph
if [ "$run_gfa" = true ]; then # -gfa
    with_level 1 pokaz_stage "Get the pangenome graph (GFA)."

    check_dir "$path_features_msa" || exit 1
    check_dir "$path_chrom"        || exit 1

    mkdir -p $path_gfa

    # Logs
    path_log_step="${path_log}gfa/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/analys_07_gfa.R \
        --path.features.msa ${path_features_msa} \
        --ref  ${ref_pref} \
        --path.chr ${path_chrom} \
        --path.gfa ${path_gfa} \
        --sim ${gfa_sim} \
        --len.min ${gfa_len} \
        --path.tmp "${path_inter}gfa/" \
        --aln.type ${aln_type} \
        --cores ${cores} \
        --path.log ${path_log_step} \
        --log.level ${log_level}

    with_level 2 pokaz_message "Step -gfa is done!"
fi


# Sequences of alignment
# if [ "$run_aln" = true ]; then # -aln
#     pokaz_stage "Get sequences of alignment."
#     Rscript $INSTALLED_PATH/analys/analys_03_seq_aln.R \
#         --path.features.msa ${path_features_msa} \
#         --ref.pref  ${ref_pref} \
#         --aln.type ${aln_type} \
#         --cores ${cores}
# fi


if [ "$run_snp" = true ]; then # -snp
    with_level 1 pokaz_stage "Get SNPs."

    check_dir "$path_features_msa" || exit 1
    check_dir "$path_seq"          || exit 1

    mkdir -p $path_snp

    if [[ -n "$acc_snp" ]]; then
        acc_arg="--acc $acc_snp"
    fi

    # Logs
    path_log_step="${path_log}snp/"
    mkdir -p ${path_log_step}

    Rscript "$INSTALLED_PATH/analys/analys_04_snp_2.R" \
        --path.features.msa "${path_features_msa}" \
        --path.snp "${path_snp}" \
        --path.seq "${path_seq}" \
        --ref "${ref_pref}" \
        --aln.type "${aln_type}" \
        --cores "${cores}" \
        --path.log ${path_log_step} \
        --log.level ${log_level} \
        $acc_arg

    with_level 2 pokaz_message "Step -snp is done!"

    # rm ${path_snp}*log
fi


# Pi diversity
if [ "$run_snp_pi" = true ]; then # -snp_pi

    with_level 1 pokaz_stage "Pi diversity."
    # Only VCF-files of this alignment type and reference: snps_<i>_<j><ref><type>_pangen.vcf
    # and the file of the accession (-snp_acc or the reference)
    if [ "$ref_pref" == "NULL" ]; then ref_suff=''; else ref_suff="_${ref_pref}"; fi
    if [ "$aln_type" == "pan" ]; then seq_suff=''; else seq_suff="_${aln_type}"; fi
    vcf_tails=("_pangen.vcf")
    acc_pi="${acc_snp}"
    if [ -z "$acc_pi" ] && [ "$ref_pref" != "NULL" ]; then acc_pi="$ref_pref"; fi
    if [ -n "$acc_pi" ]; then vcf_tails+=("_${acc_pi}.vcf"); fi

    vcf_files=""
    for vcf_file in "${path_snp}"snps_*.vcf; do
        [ -f "$vcf_file" ] || continue
        [[ "$(basename "$vcf_file")" =~ ^snps_[0-9]+_[0-9]+(.*)$ ]] || continue
        vcf_tail="${BASH_REMATCH[1]}"
        for t in "${vcf_tails[@]}"; do
            if [[ "$vcf_tail" == "${ref_suff}${seq_suff}${t}" ]]; then
                vcf_files+="${vcf_file} "
            fi
        done
    done

    if [ -z "$vcf_files" ]; then
        pokaz_error "Error: VCF-files are not found in $path_snp!"
        exit 1
    fi

    mkdir -p ${path_plots_snp}

    # Run VCF-tools
    for vcf_file in $vcf_files; do
        with_level 2 pokaz_message "VCF-tools.."
        base_name=$(basename "$vcf_file" .vcf)
        output_file="${path_snp}${base_name}_output"
        vcftools --vcf "$vcf_file" --site-pi --out "$output_file" &>/dev/null
        vcftools --vcf "$vcf_file" --extract-FORMAT-info ID --out "$output_file" &>/dev/null

        Rscript $INSTALLED_PATH/analys/analys_04_snp_plot.R \
            --path.figures ${path_plots_snp} \
            --file.pi "${output_file}.sites.pi"

        with_level 2 pokaz_message "Plink.."
        plink --vcf "${vcf_file}" --distance --out "${vcf_file}.dist" --allow-extra-chr > /dev/null

        Rscript $INSTALLED_PATH/analys/analys_04_snp_dist.R \
            --path.figures ${path_plots_snp} \
            --file.pi ${vcf_file} \
            --path.snp ${path_snp}


        # Only the files of this VCF
        rm -f "${output_file}.ID.FORMAT" "${output_file}.log"
        rm -f "${vcf_file}.dist.dist" "${vcf_file}.dist.dist.id" "${vcf_file}.dist.log" "${vcf_file}.dist.nosex"
        
    done
    with_level 2 pokaz_message "Step -snp_pi is done!"
fi


# SV calling
if [ "$run_sv_call" = true ]; then # -sv_call|-sv
    with_level 1 pokaz_stage "SV-calling"
    # Philosophy: GFF does not make any sense without a pangenome consensus fasta. 
    # So, consensus should be run before GFF
    # Therefore, sequences of seSVs could also be produced together with GFFs.

    check_dir "$path_features_msa" || exit 1
    check_dir "$path_seq"          || exit 1

    mkdir -p $path_sv
    mkdir -p $path_gff

    file_accessions="${path_inter}accessions.txt"
    # Logs
    path_log_step="${path_log}sv_calling/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/sv_01_calling.R \
        --path.features.msa ${path_features_msa} \
        --path.seq ${path_seq} \
        --path.sv ${path_sv} \
        --path.gff ${path_gff} \
        --ref  ${ref_pref} \
        --aln.type ${aln_type} \
        --acc.anal ${file_accessions} \
        --cores ${cores} \
        --giant.len ${sv_giant_len} \
        --path.log ${path_log_step} \
        --log.level ${log_level}
    
    mkdir -p $path_plots_sv

    with_level 1 pokaz_stage "Plot SV stat"

    # Logs
    path_log_step="${path_log}sv_plot_stat/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/sv_02_plot_stat.R \
        --path.features.msa ${path_features_msa} \
        --path.sv ${path_sv} \
        --path.figures ${path_plots_sv} \
        --ref  ${ref_pref} \
        --aln.type ${aln_type} \
        --path.log ${path_log_step} \
        --log.level ${log_level}

    with_level 2 pokaz_message "Step -sv is done!"
fi

# Inversions
if [ "$run_inv" = true ]; then # -inv
    with_level 1 pokaz_stage "Inversions"

    check_dir "$path_features_msa" || exit 1

    mkdir -p $path_inv

    file_accessions="${path_inter}accessions.txt"
    # Logs
    path_log_step="${path_log}inversions/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/inv_01_calling.R \
        --path.features.msa ${path_features_msa} \
        --path.inv ${path_inv} \
        --ref  ${ref_pref} \
        --aln.type ${aln_type} \
        --acc.anal ${file_accessions} \
        --len.min ${inv_len} \
        --tol ${inv_len} \
        --cores ${cores} \
        --path.log ${path_log_step} \
        --log.level ${log_level}

    with_level 2 pokaz_message "Step -inv is done!"
fi

# Plots of inversions
if [ "$run_inv_plot" = true ]; then # -inv_plot
    with_level 1 pokaz_stage "Plot inversions"

    check_dir "$path_inv" || exit 1

    mkdir -p $path_plots_inv

    # Logs
    path_log_step="${path_log}inversions_plot/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/inv_02_plot.R \
        --path.project ${path_project} \
        --path.inv ${path_inv} \
        --path.figures ${path_plots_inv} \
        --ref  ${ref_pref} \
        --aln.type ${aln_type} \
        --cores ${cores} \
        --path.log ${path_log_step} \
        --log.level ${log_level}

    with_level 2 pokaz_message "Step -inv_plot is done!"
fi

# ORFs in SVs
if [ "$run_sv_orf" = true ]; then # -sv_orf
    with_level 1 pokaz_stage "Get ORFs from SVs"

    # Logs
    path_log_step="${path_log}sv_orfs/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/sv_05_orfs.R \
        --path.sv ${path_sv} \
        --file.orfs ${file_sv_large_orfs} \
        --path.log ${path_log_step} \
        --log.level ${log_level}
fi

# Annotation groups
if [ "$run_annogroup" = true ]; then # -annogroup
    with_level 1 pokaz_stage "Annotation groups"

    check_dir "$path_features_msa" || exit 1
    path_annot=$(add_symbol_if_missing "$path_annot" "/")
    if [ ! -d "$path_annot" ]; then
        pokaz_error "Directory with annotations '$path_annot' does not exist."
        exit 1
    fi

    mkdir -p ${path_annot_res}

    # Logs
    path_log_step="${path_log}annogroups/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/analys_05_annogroups.R \
        --path.features.msa ${path_features_msa} \
        --path.annot ${path_annot} \
        --path.res ${path_annot_res} \
        --path.chr ${path_chrom} \
        --ref ${ref_pref} \
        --aln.type ${aln_type} \
        --s.chr "${annot_s_chr}" \
        --feature "${annot_feature}" \
        --path.log ${path_log_step} \
        --log.level ${log_level} \
        ${annot_snap}

    with_level 2 pokaz_message "Step -annogroup is done!"
fi


# SV on SVs
if [ "$run_sv_graph" = true ] && [ ! -f "${path_sv}seq_sv_large.fasta" ]; then # -sv_graph, SVs were not called
    pokaz_error "Error: file with large SVs does not exist, run -sv first: ${path_sv}seq_sv_large.fasta"
    exit 1
elif [ "$run_sv_graph" = true ] && [ ! -s "${path_sv}seq_sv_large.fasta" ]; then # -sv_graph, no large SVs
    with_level 1 pokaz_stage "Graph on SVs"
    with_level 1 pokaz_attention "No large SVs, step -sv_graph is skipped."
elif [ "$run_sv_graph" = true ]; then # -sv_graph

    with_level 1 pokaz_stage "Graph on SVs"

    with_level 2 pokaz_message "Similarity: ${similarity_value}. Coverage: ${coverage_value}."

    check_dir "$path_features_msa" || exit 1
    check_dir "$path_sv"           || exit 1
    check_dir "$path_plots_sv"     || exit 1

    file_sv_large=${path_sv}seq_sv_large.fasta
    file_sv_large_on_sv=${file_sv_large%.fasta}_on_sv_blast.txt
    file_sv_large_on_sv_mv="${path_sv}nestedness_sv_large_${similarity_value}_${coverage_value}.txt"

    # Table made on the previous SVs
    if [[ -f "$file_sv_large_on_sv_mv" && "$file_sv_large_on_sv_mv" -ot "$file_sv_large" ]]; then
        with_level 1 pokaz_attention "Nestedness table is older than SVs, Simsearch will be rerun."
        rm -f "$file_sv_large_on_sv_mv"
    fi

    # Tables made before -positions have no beg/end columns, the end.gap filter needs them
    if [[ -f "$file_sv_large_on_sv_mv" ]] && ! head -n 1 "$file_sv_large_on_sv_mv" | grep -qw "beg.query"; then
        with_level 1 pokaz_attention "Nestedness table has no positions, Simsearch will be rerun."
        rm -f "$file_sv_large_on_sv_mv"
    fi

    if [[ ! -f "$file_sv_large_on_sv_mv" ]]; then
        with_level 2 pokaz_message "Run Simsearch.."

        run_with_level 2 simsearch -in_seq ${file_sv_large} \
                  -on_seq ${file_sv_large} \
                  -sim ${similarity_value} \
                  -cov ${coverage_value} \
                  -positions \
                  -out ${path_sv_simsearch} \
                  -cores "${cores}"

        if [ -f "${path_sv_simsearch}seq_sv_large_${similarity_value}_${coverage_value}.txt" ]; then
            mv "${path_sv_simsearch}seq_sv_large_${similarity_value}_${coverage_value}.txt" "${file_sv_large_on_sv_mv}"
            remove_dir_if_exists "${path_sv_simsearch}"
        fi
    else
        with_level 2 pokaz_message "Simsearch was executed before."
    fi

    with_level 1 pokaz_stage "Building SV-Graph for Mobile Element Families..."

    # Logs
    path_log_step="${path_log}sv_graph/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/sv_03_graph_build2.R \
        --path.sv ${path_sv} \
        --path.figures ${path_plots_sv} \
        --file.nestedness ${file_sv_large_on_sv_mv} \
        --flag.plot ${plot_families} \
        --similarity ${similarity_value} \
        --coverage ${coverage_value} \
        --path.log ${path_log_step} \
        --log.level ${log_level}

    if [ $? -ne 0 ]; then
        pokaz_error "SV-Graph was not built"
        exit 1
    fi

    # Logs
    path_log_step="${path_log}sv_graph_candidates/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/sv_03_graph_candidates_only.R \
            --path.sv ${path_sv} \
            --path.figures ${path_plots_sv} \
            --file.nestedness ${file_sv_large_on_sv_mv} \
            --flag.plot ${plot_families} \
            --similarity ${similarity_value} \
            --coverage ${coverage_value} \
            --path.log ${path_log_step} \
            --log.level ${log_level}

    # pokaz_stage "Get ORFs from Families..."
    # Rscript $INSTALLED_PATH/analys/sv_04_orfs_in_graph.R \
    #     --path.features.msa ${path_features_msa} \
    #     --path.sv ${path_sv} \
    #     --file.orfs ${file_sv_families_orfs}

    with_level 1 pokaz_stage "Cut the nestedness table into per-family pieces..."

    # Logs
    path_log_step="${path_log}sv_family_graphs/"
    mkdir -p ${path_log_step}

    Rscript $INSTALLED_PATH/analys/sv_03b_family_graphs.R \
        --path.sv ${path_sv} \
        --similarity ${similarity_value} \
        --coverage ${coverage_value} \
        --path.log ${path_log_step} \
        --log.level ${log_level}

    with_level 2 pokaz_message "Step -sv_families is done!"
fi

# Nestedness of giant SVs: chunks of giant SVs on themselves
if [ "$run_sv_giant_nest" = true ]; then # -sv_giant_nest

    with_level 1 pokaz_stage "Nestedness of giant SVs"

    with_level 2 pokaz_message "Similarity: ${similarity_value}. Coverage: ${coverage_value}."

    check_dir "$path_sv" || exit 1

    files_sv_giant=( "${path_sv}"seq_sv_giant_*.fasta )
    if [ ! -s "${files_sv_giant[0]}" ]; then
        with_level 1 pokaz_attention "No giant SVs, step -sv_giant_nest is skipped. Run -sv with -sv_giant first."
    fi

    for file_sv_giant in "${files_sv_giant[@]}"; do
        [ -s "${file_sv_giant}" ] || continue

        giant_pref=$(basename "${file_sv_giant}" .fasta)
        giant_pref=${giant_pref#seq_}
        file_sv_giant_nest="${path_sv}nestedness_${giant_pref}_${similarity_value}_${coverage_value}.txt"

        if [[ -f "$file_sv_giant_nest" && "$file_sv_giant_nest" -ot "$file_sv_giant" ]]; then
            with_level 1 pokaz_attention "Nestedness for ${giant_pref} is older than SVs, it will be estimated again."
            rm -f "$file_sv_giant_nest"
        fi

        if [[ -f "$file_sv_giant_nest" ]]; then
            with_level 2 pokaz_message "Nestedness for ${giant_pref} was estimated before."
            continue
        fi

        path_sv_giant_blast="${path_sv}blast_${giant_pref}/"
        mkdir -p ${path_sv_giant_blast}

        file_sv_giant_chunks="${path_sv_giant_blast}${giant_pref}_chunks.fasta"
        file_sv_giant_blast="${path_sv_giant_blast}${giant_pref}_chunks_blast.txt"

        with_level 2 pokaz_message "Cut ${giant_pref} into chunks.."

        # Logs
        path_log_step="${path_log}sv_giant_chunks/"
        mkdir -p ${path_log_step}

        Rscript $INSTALLED_PATH/analys/sv_10_giant_chunks.R \
            --file.giant ${file_sv_giant} \
            --file.chunks ${file_sv_giant_chunks} \
            --chunk.len 1000 \
            --path.log ${path_log_step} \
            --log.level ${log_level}

        with_level 2 pokaz_message "BLAST of chunks on ${giant_pref}.."
        makeblastdb -in "${file_sv_giant}" -dbtype nucl -out "${path_sv_giant_blast}${giant_pref}" > /dev/null

        # Top-5 targets per chunk besides the SV itself
        blastn -db "${path_sv_giant_blast}${giant_pref}" \
               -query "${file_sv_giant_chunks}" \
               -out "${file_sv_giant_blast}" \
               -outfmt "6 qseqid qstart qend sstart send pident length sseqid qlen slen" \
               -perc_identity "$((similarity_value - 1))" \
               -max_target_seqs 6 \
               -num_threads "${cores}"

        with_level 2 pokaz_message "Stitch the hits.."

        # Logs
        path_log_step="${path_log}sv_giant_nest/"
        mkdir -p ${path_log_step}

        Rscript $INSTALLED_PATH/analys/sv_10_giant_nest.R \
            --file.giant ${file_sv_giant} \
            --file.blast ${file_sv_giant_blast} \
            --file.out ${file_sv_giant_nest} \
            --similarity ${similarity_value} \
            --coverage ${coverage_value} \
            --path.log ${path_log_step} \
            --log.level ${log_level}

        remove_dir_if_exists "${path_sv_giant_blast}"
    done

    with_level 2 pokaz_message "Step -sv_giant_nest is done!"
fi

# Structural order of the families: LTR / TIR / poly-A
# Switched off, the logic is in progress
# if [ "$run_sv_te_order" = true ]; then # -sv_te_order
#
#     pokaz_stage "Structural order of SV families (LTR / TIR / poly-A)"
#
#     check_dir "$path_sv" || exit 1
#
#     file_sv_families="${path_sv}sv_families_${similarity_value}_${coverage_value}.txt"
#     file_sv_te_order="${path_sv}sv_te_order_${similarity_value}_${coverage_value}.txt"
#     file_sv_te_order_repr="${path_sv}sv_te_order_${similarity_value}_${coverage_value}_repr.txt"
#
#     if [ ! -f "${file_sv_families}" ] && [ "$run_sv_graph" = true ]; then
#         # -sv_families ran in this call and built no families
#         pokaz_attention "No SV families were built, step -sv_te_order is skipped."
#     else
#         if [ ! -f "${file_sv_families}" ]; then
#             pokaz_error "File with families does not exist: ${file_sv_families}"
#             pokaz_attention "Please run the step -sv_families with the same -sim and -cov values."
#             exit 1
#         fi
#
#         Rscript $INSTALLED_PATH/analys/sv_07_te_order.R \
#             --path.sv ${path_sv} \
#             --file.families ${file_sv_families} \
#             --file.out ${file_sv_te_order} \
#             --file.out.repr ${file_sv_te_order_repr}
#
#         pokaz_message "Step -sv_te_order is done!"
#     fi
# fi

# Consensus sequences of the families, boundaries by copies and TSD
if [ "$run_sv_cons" = true ]; then # -sv_cons

    with_level 1 pokaz_stage "Consensus sequences of SV families"

    check_dir "$path_sv" || exit 1

    file_sv_families="${path_sv}sv_families_${similarity_value}_${coverage_value}.txt"

    if [ ! -f "${file_sv_families}" ] && [ "$run_sv_graph" = true ]; then
        # -sv_families ran in this call and built no families
        with_level 1 pokaz_attention "No SV families were built, step -sv_cons is skipped."
    else
        if [ ! -f "${file_sv_families}" ]; then
            pokaz_error "File with families does not exist: ${file_sv_families}"
            pokaz_attention "Please run the step -sv_families with the same -sim and -cov values."
            exit 1
        fi

        # Logs
        path_log_step="${path_log}sv_family_cons/"
        mkdir -p ${path_log_step}

        Rscript $INSTALLED_PATH/analys/sv_08_family_cons.R \
            --path.sv ${path_sv} \
            --path.cons ${path_sv_inter} \
            --path.out ${path_sv_inter} \
            --similarity ${similarity_value} \
            --coverage ${coverage_value} \
            --cores ${cores} \
            --path.log ${path_log_step} \
            --log.level ${log_level}

        with_level 1 pokaz_stage "Boundaries of the consensus sequences by their copies (${sv_cons_target})..."

        if [ "$sv_cons_target" = "genomes" ]; then
            check_dir "$path_chrom" || exit 1
            target_args=(--target genomes --path.genomes ${path_chrom})
        else
            check_dir "$path_seq" || exit 1
            target_args=(--target pan --path.seq ${path_seq} --seq.suff=${sv_suff})
        fi

        # Logs
        path_log_step="${path_log}sv_family_extend/"
        mkdir -p ${path_log_step}

        Rscript $INSTALLED_PATH/analys/sv_09_family_extend.R \
            --path.sv ${path_sv} \
            --path.cons ${path_sv_inter} \
            --aln.type ${aln_type:-pan} \
            "${target_args[@]}" \
            --similarity ${similarity_value} \
            --coverage ${coverage_value} \
            --cores ${cores} \
            --path.log ${path_log_step} \
            --log.level ${log_level}

        with_level 2 pokaz_message "Step -sv_cons is done!"
    fi
fi

# BLAST ORFs against the database
if [ "$run_sv_sim_prot" = true ]; then # -sv_sim_prot

    if [ ! -f "${set_file_prot}" ]; then
        pokaz_error "File with proteins does not exist, provide an existing file."
        exit 1
    elif [ -f "${file_sv_large_orfs}" ]; then

        # Define the output file
        file_sv_large_on_set="${path_sv}sv_large_orfs_on_set.txt"
        if [ -f "$file_sv_large_on_set" ]; then
            with_level 1 pokaz_attention "Warning: you have already run the search for ORFs of SVs against a database."
            timestamp=$(date +%Y%m%d_%H%M%S)
            file_sv_large_on_set="${path_sv}sv_large_orfs_on_set_${timestamp}.txt"
            with_level 1 pokaz_message "The result of the new search will be saved in: ${file_sv_large_on_set}"
        else
            with_level 2 pokaz_message "The result of the search for ORFs of SVs against the database will be saved in: ${file_sv_large_on_set}."
        fi

        path_simsearch_out="${path_sv}.simsearch/"
        # simsearch -in_seq "${file_sv_large_orfs}" \
        #           -on_seq ${set_file_prot} \
        #           -out ${path_simsearch_out} \
        #           -cores "${cores}" \
        #           -prot \
        #           -sim 10 \
        #           -cov 80 

        set_file_base_prot="$(basename "$set_file_prot")"
        makeblastdb -in "$set_file_prot" -dbtype prot -out "${path_simsearch_out}${set_file_base_prot}" > /dev/null

        # Run blast
        with_level 1 pokaz_stage "BLAST on proteins..."

        blastp -db "${path_simsearch_out}${set_file_base_prot}" \
               -query "${file_sv_large_orfs}" \
               -out ${file_sv_large_on_set} \
               -outfmt "6 qseqid qstart qend sstart send pident length sseqid  qlen slen" \
               -num_threads "${cores}"
    else
        pokaz_error "File with ORFs does not exist, BLAST against proteins was not performed."
        exit 1
    fi

fi

# Similarity with the set of sequences


# Run SV similarity search if requested
if [[ "${run_sv_sim}" == "true" ]]; then  # -sv_sim
    check_missing_variable "set_file"

    
    if [ ! -f "${set_file}" ]; then
        pokaz_error "Error: file with sequences does not exist: ${set_file}"
        exit 1
    fi

    set_file_base="$(basename "${set_file%.*}")"
    file_sv_large_on_set="${path_sv}/nestedness_sv_large_on_${set_file_base}.txt"

    # Results are named by the file name: two different files with one name would share them
    set_file_abs="$(realpath "${set_file}")"
    file_sv_sim_sources="${path_sv}.sv_sim_sources.txt"
    set_file_prev=""
    if [ -f "$file_sv_sim_sources" ]; then
        set_file_prev=$(awk -F'\t' -v b="$set_file_base" '$1 == b {print $2}' "$file_sv_sim_sources" | head -n 1)
        if [ -n "$set_file_prev" ] && [ "$set_file_prev" != "$set_file_abs" ]; then
            pokaz_error "Error: another file with the name '${set_file_base}' was used before: ${set_file_prev}. Rename ${set_file}"
            exit 1
        fi
    fi

    # If result already exists, write to a timestamped file instead of clobbering
    if [[ -f "$file_sv_large_on_set" ]]; then
        with_level 1 pokaz_attention "Warning: you have already run the search for ORFs of SVs against a database."
        timestamp="$(date +%Y%m%d_%H%M%S)"
        file_sv_large_on_set="${path_sv}/sv_large_on_${set_file_base}_${timestamp}.txt"
        with_level 1 pokaz_message "The result of the new search will be saved in: ${file_sv_large_on_set}"
    else
        with_level 2 pokaz_message "The result of the search for ORFs of SVs against the database will be saved in: ${file_sv_large_on_set}."
    fi

    # Temporary output directory for simsearch; keep it hidden (leading dot)
    path_simsearch_out="${path_sv}/.simsearch_on_${set_file_base}/"
    mkdir -p "${path_simsearch_out}"

    # --- Run simsearch ---
    run_with_level 2 simsearch \
        -in_seq  "${path_sv}/seq_sv_large.fasta" \
        -on_seq  "${set_file}" \
        -out     "${path_simsearch_out}" \
        -cores   "${cores}" \
        -sim     "${similarity_value}" \
        -cov     "${coverage_value}"

    # The summary file written by simsearch: the folder belongs to this file with sequences only,
    # so its name is not reconstructed from the name of the file
    files_out=( "${path_simsearch_out}"*_${similarity_value}_${coverage_value}.txt )
    expected_out="${path_simsearch_out}*_${similarity_value}_${coverage_value}.txt"
    if [[ ${#files_out[@]} -eq 1 && -f "${files_out[0]}" ]]; then
        expected_out="${files_out[0]}"
    fi

    if [[ -f "${expected_out}" ]]; then
        mv -f "${expected_out}" "${file_sv_large_on_set}"
        if [ -z "$set_file_prev" ]; then
            printf "%s\t%s\n" "$set_file_base" "$set_file_abs" >> "$file_sv_sim_sources"
        fi
        rm -rf "${path_simsearch_out}"
        with_level 1 pokaz_message "Search finished. Results saved to: ${file_sv_large_on_set}"
    else
        pokaz_attention "simsearch did not produce the expected file: ${expected_out}"
        pokaz_message "Keeping intermediate directory for inspection: ${path_simsearch_out}"
        exit 1
    fi
fi

with_level 1 pokaz_message "Script completed successfully"
