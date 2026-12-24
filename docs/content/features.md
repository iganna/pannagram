# Extract Features from Alignments

After running the `pannagram` alignment pipeline, the `features` command extracts features from the alignment.  
You can request several steps in one command. Include the required steps unless their outputs are already available.

## Choose a result

For a completed [reference-free alignment](#/alignment_modes/reference-free), add the options below to `features -path_project "${PATH_PROJECT}"`. Paths are relative to the project.

| Result | Options starting from the alignment | Example output |
|---|---|---|
| [Synteny](#/features_summary) | `-synteny` | `plots/synteny_pan/` |
| [Consensus](#/features_summary) | `-consensus` | `features/consensus/seq_*.h5` |
| [Pangenome graph](#/features_summary/gfa) | `-gfa` | `features/gfa/pangen.gfa` |
| [SNPs and consensus FASTA](#/features_snp) | `-seq_snp` | `features/snp/snps_*_pangen.vcf` |
| [SNPs and diversity](#/features_snp) | `-consensus -snp -snp_pi` | `features/snp/*sites.pi` |
| [Structural variants](#/features_sv) | `-consensus -sv` | `features/sv/seq_sv_large.fasta` |
| [Mobile element families](#/features_sv/families) | `-consensus -sv -sv_families` | `features/sv/sv_families_*.txt` |
| [Inversions with plots](#/features_inv) | `-synteny -inv -inv_plot` | `features/inversions/inversions.txt` |
| [Gene annotations](#/features_genes) | `-annogroup PATH` | `features/annotation/correspondence.txt` |

If you plan to call SVs, use `-consensus`. The faster `-seq_snp` step does not create the required `seq_*.h5` files.

## Choose the alignment

By default, features are extracted from the reference-free alignment (`pan_*.h5`).

- `-ref ${REF_NAME}` – use the reference-based alignment to this genome.
- `-aln_type <TYPE>` – use another alignment from `features/alignments/`, e.g. `-aln_type synteny` for syntenic positions only.

In both cases the type of the alignment is added to the names of output files or folders, so the default results are not overwritten.

With `-ref`, SV calling does not produce GFF files. The options `-sv_families`, `-sv_cons`, `-sv_orf`, `-sv_sim`, `-sv_sim_prot` and `-sv_giant_nest` require an alignment without `-ref`.

## Steps and dependencies

| Step | Flag | Requires |
|---|---|---|
| **Alignment summary** | | |
| Synteny blocks | `-synteny` | alignment |
| Consensus sequences | `-consensus` | alignment |
| Pangenome graph | `-gfa` | alignment |
| **SNPs and diversity** | | |
| SNPs | `-snp` | `-consensus` |
| Consensus and SNPs in one pass | `-seq_snp` | alignment |
| π-diversity | `-snp_pi` | `-snp` or `-seq_snp` |
| **SVs and Mobile Element Families** | | |
| SVs | `-sv` | `-consensus` |
| SV families | `-sv_families` | `-sv` |
| Consensus sequences of families | `-sv_cons` | `-sv_families` |
| ORFs in SVs | `-sv_orf` | `-sv` |
| Comparison with other sequences | `-sv_sim <file>` | `-sv` |
| **Inversions** | | |
| Inversions | `-inv` | alignment |
| Plots of inversions | `-inv_plot` | `-inv`, `-synteny` |
| **Gene annotation** | | |
| Annotation groups | `-annogroup <path>` | alignment |

## Run the main steps on a reference-free alignment

```bash
features -path_project ${PATH_PROJECT} \
         -synteny -consensus \
         -snp -snp_pi \
         -sv -sv_families -sv_orf \
         -inv -inv_plot \
         -cores 8
```


[Browse output files](#/home_output_data) · [Explore results in R](#/library/projects)
