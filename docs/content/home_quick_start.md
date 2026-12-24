# First run

[Install Pannagram](#/home_install) and activate its environment. If you need sample data, follow the [full workshop](#/workshop).

This example uses at least two [genome assemblies](#/home_input_data) with the same number of sequences and corresponding chromosomes in the same order. If you are unsure, [check chromosome correspondence](#/alignment_modes/preliminary) first.

Replace the paths below. Use a new project directory to avoid overwriting existing files.

```bash
PATH_GENOMES=/absolute/path/to/genomes
PATH_PROJECT=/absolute/path/to/new_project
```

- `PATH_GENOMES` - Path to the folder containing input genomes
- `PATH_PROJECT` - Path to the output project directory


## Reference-Free Pangenome Alignment

Run the following command to perform a reference-free pangenome alignment:

```bash
pannagram  -path_genomes ${PATH_GENOMES} \
           -path_project ${PATH_PROJECT} \
           -cores 8
```

Look for `pan_*.h5` in `${PATH_PROJECT}/features/alignments/`, one alignment per chromosome.

## Feature Calling

After the alignment step is complete, run the feature-calling module to get the main genomic features:

```bash
features  -path_project ${PATH_PROJECT} \
          -synteny \
          -consensus \
          -snp \
          -snp_pi \
          -sv \
          -sv_families \
          -cores 8
```

All results will be saved under ${PATH_PROJECT} after both steps are complete:

```
PATH_PROJECT/  
├── features/     ← main analysis outputs  
└── plots/        ← visualizations and figures  
```

For example, `features/snp/snps_*_pangen.vcf` reports SNPs in [pangenome coordinates](#/coordinates).

[Browse output files](#/home_output_data) · [Choose another analysis](#/features) · [Explore the project in R](#/library/projects)
