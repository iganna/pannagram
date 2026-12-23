print_usage() {
    cat << EOF
Usage: ${0##*/} -path_project PROJECT_DIR
                [-ref REF]
                [-h] [-cores NUM_CORES] [-log LOG_LEVEL]
                [-synteny] [-consensus] [-snp]
                [-aln_type ALN_TYPE]


This script manages various genomic analyses and alignments.

Options:
    -h, --help                      Display this help message and exit;
    -cores NUM_CORES                Number of cores for parallel processing (default is 1);
    -log LOG_LEVEL                  The level of logging to be shown on the screen;
                                    Options: 
                                        0 - off (only errors)
                                        1 - step names and warnings (default)
                                        2 - step progress
                                        3 - full logging

    -path_project PROJECT_DIR       Path to pannagram (project) output directory;

    -ref REF                        Prefix for the gaccession, which was used to sort the alignment;
    -synteny                        Get positions of synteny blocks between accessions;
    -consensus                      Obtain consensus sequence for the pangenome alignment;
    -snp                            Get VCF file with SNPs;
    -snp_acc ACC                    With -snp or -seq_snp: also the VCF file in coordinates of ACC;
    -seq_snp                        consensus and SNPs in one pass, straight from
                                    the alignment and chromosomes (the same files as -consensus -snp);
    -snp_singer                     With -seq_snp: also save VCF files for SINGER (singer_*.vcf):
                                    biallelic positions without gaps, haploid genotypes;
    -gfa                            pangenome graph in the GFA 1.1 format
                                    (features/gfa/pangen*.gfa): segments, links and walks (W)
                                    of accessions in their own coordinates, e.g. for vg giraffe;
    -gfa_sim SIM                    With -gfa: neighbouring bubbles with the same groups of accessions
                                    and the similarity below SIM % are one bubble (default: 70);
    -gfa_len LEN                    With -gfa: minimal length of such a divergent region (default: 50);

    -sv                             SV calling;
    -sv_giant LEN                   With -sv: also save sequences of SVs from 30000 to LEN bp
                                    to seq_sv_giant_<LEN>.fasta (e.g. 300000 -> seq_sv_giant_300k.fasta);
    -sv_families                    Create the Graph of SVs;
    -sv_giant_nest                  Nestedness of giant SVs (from -sv_giant): 1kb chunks are BLASTed
                                    on giant SVs and stitched back, nestedness_sv_giant_<LEN>_<sim>_<cov>.txt;
    -sv_cons                        Consensus sequences of SV families; their boundaries are refined
                                    by the copies in the genome and TSD (sv_families_cons_*, sv_families_tsd_*);
    -sv_cons_target TARGET          Where -sv_cons searches the copies: pan (consensus of the pangenome)
                                    or genomes (every genome separately) (default: pan);

    -annogroup PATH_ANNOT           Annotation groups: genes of the accessions arranged by the pangenome,
                                    correspondence table and annotation projected to every accession.
                                    PATH_ANNOT contains <accession>.gff files, for all or some accessions;
                                    results are in features/annotation/ (annotation_<ALN_TYPE>[_<REF>]/
                                    for other alignment types and references);
    -annot_chr FORMAT               Chromosome names in GFF are '<anything>FORMAT<number>' (default: '_Chr');
    -annot_feature TYPES            Types of the top-level features to group, comma-separated (default: all);
    -annot_snap                     Keep a gene with an unaligned end, moving the end inwards;


    -inv                            inversions, one row per inversion, the orientation of every accession
                                    relative to the pangenome coordinate (1, -1, 0 - no data);
                                    nested inversions are found by positions; complex rearrangements
                                    are saved separately (features/inversions/);
    -inv_len LEN                    With -inv: minimal length of an inversion and the tolerance
                                    of ragged ends of breakpoints (default: 1000);
    -inv_plot                       pictures of the inversions on the synteny plot, one per chromosome,
                                    the accessions with an inversion are framed and labeled with the ids from the table
                                    (plots/inversions/). Needs the table of inversions (-inv) and the synteny blocks (-blocks);

    -sv_acc ACC                     Accepted for compatibility: it has no effect now;

    -aln_type ALN_TYPE              Set the type of alignment (default: 'pan');

Examples:
    ${0##*/}  -path_project '<project_dir>' -ref '<reference_name>' -synteny -consensus -snp -sv -cores 4
    ${0##*/}  -path_project '<project_dir>' -sv -sv_families -cores 4

EOF
}
