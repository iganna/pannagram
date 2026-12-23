path_log="${path_project}.logs/"

path_features="${path_project}features/"
path_features_msa="${path_features}alignments/"
path_snp="$path_features/snp/"
path_seq="$path_features/consensus/"
path_gfa="${path_features}gfa/"
# SV output of every alignment type but the default ('pan') lives in its own folder:
# sv/ for pan, sv_<type>/ otherwise (same rule as seq.suff in chunk_combinations.R).
# With one shared folder an -aln_type extra1 run overwrote the pan SVs, GFFs, families
# and ORFs, as all file names inside are the same.
if [ -z "${aln_type}" ] || [ "${aln_type}" == "pan" ]; then
    sv_suff=''
else
    sv_suff="_${aln_type}"
fi

path_sv="$path_features/sv${sv_suff}/"
path_sv_simsearch="$path_sv/simsearch_sv_large/"
path_gff="$path_sv/gff/"
path_inv="$path_features/inversions${sv_suff}/"
# Annotation groups: annotation/ for pan, annotation_<type>/ otherwise, and the reference
# of a reference-based alignment (several references share the type 'ref')
annot_suff="${sv_suff}"
if [ -n "${ref_pref:-}" ] && [ "${ref_pref}" != "NULL" ]; then
    annot_suff="${annot_suff}_${ref_pref}"
fi
path_annot_res="${path_features}annotation${annot_suff}/"

# Canonical ORF output-file names (single source of truth). Passed downstream as
# --file.orfs to the R scripts and used as the blastp query; do not re-literal.
file_sv_large_orfs="${path_sv}seq_sv_large_orfs.fasta"        # -sv_orf output / -sv_sim_prot query
file_sv_families_orfs="${path_sv}seq_sv_families_orfs.fasta"  # ORF-in-graph (sv_04) output

path_inter="${path_project}.intermediate/"
path_alignment="${path_inter}alignments/"
path_inter_msa="${path_inter}msa/"
path_blast="${path_inter}blast/"
path_inter_synteny="${path_inter}inter_synteny/"
path_mafft="${path_inter}mafft/"
path_chrom="${path_inter}chromosomes/"
path_parts="${path_chrom}parts/"
path_parts_mirror="${path_chrom}parts_mirror/"
path_orf="${path_inter}orf/"
path_sv_inter="${path_inter}sv${sv_suff}/"
path_extra="${path_inter}/extra/"

path_plots="${path_project}plots/"
path_plots_snp="${path_plots}snp/"
path_plots_sv="${path_plots}sv${sv_suff}/"
path_plots_synteny="${path_plots}synteny_pan/"
path_plots_pairwise="${path_plots}synteny_ref/"
path_plots_inv="${path_plots}inversions${sv_suff}/"


function check_dir() {
  local dir="$1"

  if [[ -z "$dir" ]]; then
    pokaz_error "Missing check_dir only argument" >&2
    return 1
  fi

  if [[ ! -d "$dir" ]]; then
    pokaz_error "Expected '$dir' does not exist or is not a directory." >&2
    return 1
  fi

  if [[ ! -w "$dir" ]]; then
    pokaz_error "Alas! '$dir' is not writable." >&2
    return 1
  fi

  return 0
}