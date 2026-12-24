# Coordinates and terminology

| Term | Meaning in Pannagram |
|---|---|
| Accession | Genome file name without the FASTA extension. For example, `GCA_000005845.2.fasta` gives `GCA_000005845.2`. |
| Chromosome index | Sequence number in a genome file. `-nchr 1` selects the first sequence in each file. |
| Reference genome | Genome specified by `-ref` for a preliminary or reference-based alignment. |
| Temporary references | Genomes whose reference-based alignments are combined in [reference-free mode](#/alignment_modes/reference-free). Use `-refs` to select them. |
| Pangenome coordinate | Position in the common alignment. Positions in the [consensus FASTA](#/features_summary) correspond to these coordinates. |
| Genome coordinate | Position in a specific accession. Use `-snp_acc` to report [SNPs](#/features_snp) in that genome as well. |
| MEF | Mobile element families. Each connected component of the [SV graph](#/features_sv/families) represents a family. |

## Reading file names

In `pan_1_1.h5`, the first chromosomes of the genomes are aligned together. In `ref_<N>_<M>_<REF_NAME>.h5`, N is the query chromosome and M is the reference chromosome. See [alignment files](#/alignment_modes/alignment-files).

For example, `snps_1_1_pangen.vcf` uses pangenome coordinates. To work with positions in R, [convert coordinates](#/library_liftover) or [extract a region](#/library_cutaln) using the accession that defines the coordinates.
