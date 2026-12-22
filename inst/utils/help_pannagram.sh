#[-path_chrom PATH_CHROM] [-path_parts PATH_PARTS]
# -path_chrom PATH_CHROM      Path to the folder with individual chromosomes in separate files. 
# -path_parts PATH_PARTS      Path to the folder with files of chromosomal parts.

# Function to display a long help message
print_usage_detailed() {
    pokaz_help

    cat << EOF
pannagram performs alignment of query genomes to the reference genome.

PRE: parameters for the PREliminary alignment:
${0##*/} -path_genomes INPUT_DIR -path_project PROJECT_DIR -pre 
         -ref REF_NAME 
         [-nchr NUM_OF_CHR] 
         [-nchr_ref NUM_OF_CHR_IN_REF] 
         [-one2one]
         [OTHER PARAMETERS]

REF: parameters for the REF-base alignment:
${0##*/} -path_genomes INPUT_DIR -path_project PROJECT_DIR 
         -ref REF_NAME 
         -nchr N_CHR_QUERY 
         [-nchr_ref N_CHR_REF]
         [-all2all]
         [OTHER PARAMETERS]

MGA: parameters for the Multiple Genome Alignment:
${0##*/} -path_genomes INPUT_DIR -path_project PROJECT_DIR
        [-refs REFS_NAMES]
        [-nref NUM_OF_REFS]
        [-nchr NUM_OF_CHRS]
        [-all2all]
        [OTHER PARAMETERS]

OTHER PARAMETERS:
    [-h] [-s STAGE] [-cores CORES] [-log LOG_LEVEL]
    [-e STAGE] [-cleanup] [-one_step] [-include_repeats] [-extra]
    [-path_ref PATH_CHR_REF]
    [-p_ident P_IDENT] [-part_len PART_LEN] [-word_size WORD_SIZE]
    [-word_size_gap N] [-p_ident_gap P] [-max_len_gap LEN]
    [-accessions ACC_FILE] [-combinations COMB_FILE]
--------------------------------------------------------------------

PARAMETERS EXPLAINED:
    -h, -help                       Display this help messages and exit;
    -s, -stage STAGE                Specify the stage from which to run (a stage number);
                                    If not provided, the last interrupted stage will be re-run;
    -e, -end STAGE                  Last stage to run;
    -one_step, -1s                  Run only the stage given by -s;
    -cleanup                        Remove the results of the stages to be run before running them
                                    (without it, finished parts are kept and skipped);
    -cores CORES                    Number of cores for parallel processing. Default is 1;
    -log LOG_LEVEL                  The level of logging to be shown on the screen;
                                    Options: 
                                        0 - off
                                        1 - step names (default)
                                        2 - step progress
                                        3 - full logging (visible only with '-cores 1')
        
    * Required parameters:
        -path_genomes INPUT_DIR     Directory with query genomes.
                                    Processed file suffixes: .fasta, .fna, .fa, .fas;
        -path_project PROJECT_DIR
                                    Path to pannagram (project) output directory;


    * Optional parameters for REF-based alignments:
        -pre                        Flag for only the 'PRElimilary' stages;
        -ref REF_NAME               Name of the reference genome: REF_NAME.fasta;
                                    Names should NOT contain '_chr' as a substring;
        -nchr_ref N_CHR_REF         Number of chromosomes in the reference genome;
        -nchr     N_CHR_QUERY       Number of chromosomes in the query genome;

    * Optional parameters for MSA:
        -refs REFS_NAMES            Names of reference genomes for randomisation;
                                    Names should NOT contain '_chr' as a substring;
        -nref NUM_OF_REFS           Number of reference genomes for randomising,
                                    when -refs is not specified;
        -nchr NUM_OF_CHRS           Number of chromosomes in both reference and query genomes;

    * Optional paths:
        -path_ref PATH_CHR_REF      Path where the reference genome is stored. 
                                    Do not provide if it's the same folder as the path with query genomes;

    * Input Design Handling:
        -one2one                    Flag for straightforward pairwise alignment of chromosomes,
                                    matching each chromosome sequentially with its corresponding one 
                                    This is default: for REF and MSA mods;
        -all2all                    Flag for aligning all chromosomes to all;
                                    This is default for PRE mode;
        -accessions ACC_FILE        File with accessions to analyze. Accessions should be in rows;
        -combinations COMB_FILE     File with combinations to analyze;

    * Tuning parameters:
        -no_plot                    Flag to skip the synteny plotting step (step numbering is preserved);
        -keep_inter                 Flag to keep intermediate files, which are removed by default;
        -no_trans                   pannagram_n: skip the translocation check (trans_*.h5);
        -fastga                     pannagram_n: FastGA on whole genomes (default),
                                    -part_len and -word_size are not used; gaps stay with BLAST;
                                    FastGA must be in PATH or in the folder \$FASTGA_BIN;
        -blast                      pannagram_n: BLAST of parts instead of FastGA;
                                    a running project keeps its aligner, a change needs another -path_project;
        -extra_aligner D|Dplus      pannagram_n: aligner of the extra long fragments (both comb_12):
                                    D - Boundary D (default), Dplus - D and one pass of D+;
                                    a change recomputes the extra stages from comb_12_extra1;
        -include_repeats            Flag to keep repeats (they are filtered by default);
        -extra                      Flag to run the extra steps after the alignment;
        -rev                        Flag to use the reversed (mirror) parts of the chromosomes;
        -orf                        Flag to run the ORF finder;
        -p_ident P_IDENT            Percentage identity threshold (default: 85);
        -part_len PART_LEN          Fragments to which each chromosome should be cut (default value: 1000).
        -word_size WORD_SIZE        blastn word_size for the part-vs-reference search (default: 28);
        -word_size_gap N            blastn word_size for the search in gaps (default: 15);
        -p_ident_gap P              Percentage identity threshold in gaps (default: 85);
        -max_len_gap LEN            Maximal length of a gap aligned with MAFFT (default: 25000).

EOF
}

# Function to display examples
print_examples() {
    cat << EOF
The simplest examples:
* REF-base preliminary run:
    ${0##*/} -cores 4 -path_genomes '<genomes_dir>' -path_project '<project_dir>' -ref '<reference_name>' -pre
* REF-base:
    ${0##*/} -cores 4 -path_genomes '<genomes_dir>' -path_project '<project_dir>' -ref '<reference_name>'
* MSA:
    ${0##*/} -cores 4 -path_genomes '<genomes_dir>' -path_project '<project_dir>'

EOF
}
