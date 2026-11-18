print_usage() {
    cat << EOF
Usage: ${0##*/} -path_project PROJECT_DIR
                [-ref REF]
                [-h] [-cores NUM_CORES]
                [-synteny] [-consensus] [-aln] [-snp]
                [-aln_type ALN_TYPE]


This script manages various genomic analyses and alignments.

Options:
    -h, --help                      Display this help message and exit;
    -cores NUM_CORES                Number of cores for parallel processing (default is 1);

    -path_project PROJECT_DIR       Path to pannagram (project) output directory;

    -ref REF                        Prefix for the gaccession, which was used to sort the alignment;
    -synteny                        Get positions of synteny blocks between accessions;
    -consensus                      Obtain consensus sequence for the pangenome alignment;
    -snp                            Get VCF file with SNPs;

    -sv                             SV calling;
    -sv_giant LEN                   With -sv: also save sequences of SVs from 30000 to LEN bp
                                    to seq_sv_giant_<LEN>.fasta (e.g. 300000 -> seq_sv_giant_300k.fasta);
    -sv_families                    Create the Graph of SVs;
    -sv_giant_nest                  Nestedness of giant SVs (from -sv_giant): 1kb chunks are BLASTed
                                    on giant SVs and stitched back, nestedness_sv_giant_<LEN>_<sim>_<cov>.txt;
    -sv_te_order                    Structural order (LTR / TIR / poly-A) of SV families;
    -sv_cons                        Consensus sequences of SV families; their boundaries are refined
                                    by the copies in the genome and TSD (sv_families_cons_ext_*, sv_families_tsd_*);
    -sv_cons_target TARGET          Where -sv_cons searches the copies: pan (consensus of the pangenome)
                                    or genomes (every genome separately) (default: pan);

    -annogroup PATH_ANNOT           Annotation groups: genes of the accessions arranged by the pangenome,
                                    correspondence table and annotation projected to every accession.
                                    PATH_ANNOT contains <accession>.gff files, for all or some accessions;
    -annot_chr FORMAT               Chromosome names in GFF are '<anything>FORMAT<number>' (default: '_Chr');
    -annot_feature TYPES            Types of the top-level features to group, comma-separated (default: all);
    -annot_snap                     Keep a gene with an unaligned end, moving the end inwards;


    -aln_type ALN_TYPE              Set the type of alignment (default: 'pan');

Examples:
    ${0##*/}  -path_project '<project_dir>' -ref '<reference_name>' -synteny -consensus -snp -sv -sv_families -cores 4

EOF
}
