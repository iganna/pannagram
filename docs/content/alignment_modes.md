# Building Alignments in Different Modes

Before running the alignment, define the key working paths in the command line:
- `PATH_GENOMES` - the path to the data folder containing files with whole genomes.
- `PATH_PROJECT` - the path to the output directory


> ⚠️ **Warning:**  
> Ensure that `PATH_PROJECT` is set to a completely new folder. Existing files in this directory may be overwritten.


## **`I`** Preliminary Mode

[Set the input and project paths](#/alignment_modes) before starting a new alignment.

The **preliminary mode does not** perform a full pangenome reconstruction.  
It creates reference-based skeleton alignments for a quick visual check of your input data.  
This helps you verify chromosome correspondence before running a full analysis.

This mode **requires** the name of the genome that will be used as the **reference**.

Run Pannagram in preliminary mode:
```bash
# Define the reference genome name
REF_NAME="RefGenomeName"

# Run Pannagram in preliminary mode
pannagram -pre \
          -path_genomes ${PATH_GENOMES} \
          -path_project ${PATH_PROJECT} \
          -ref ${REF_NAME} \
          -cores 8

```

As a result, you will get a dot plot visualization of the reference-based alignments in PNG format.
It can be found at the following path:

```
${PATH_PROJECT}/
└── plots/
    └── synteny_ref/
        └── ${REF_NAME}/   ← The resulting dot plots are here.
```

On the resulting plots, the chromosomes of the reference genome are shown on the Vertical axis, while those of the aligned genome are shown on the Horizontal axis.  
Chromosomes are separated by vertical and horizontal lines.  
Below are examples of such dot plots: one for the *Arabidopsis lyrata* genome aligned to *Arabidopsis thaliana*, and another showing a comparison of two *Euwallacea fornicatus* genomes.

<div style="width:50%; display:flex; justify-content:center; align-items:center;">
  <div style="width:50%; text-align:center;">
    <img src="images/synteny_pw_0-11B21.png" alt="Dotplot of A. thaliana and A. lyrata chromosomes" style="width:100%; object-fit:cover;"/>
    <div><sub><i>A. thaliana</i> vs <i>A. lyrata</i></sub></div>
  </div>
  <div style="width:50%; text-align:center;">
    <img src="images/synteny_pw_insect_euwallacea_fornicatus.png" alt="Dotplot comparing two Euwallacea fornicatus genomes" style="width:100%; object-fit:cover;"/>
    <div><sub>Two genomes of <i>Euwallacea fornicatus</i></sub></div>
  </div>
</div>


> 💡 **Tips:**  
> 1. If the chromosomes are not sorted but there is a one-to-one correspondence, it is recommended to reorder the original genome-files so that the chromosomes are arranged in the same order. This can be done automatically using the [chromotools](#/chromotools) module.
> 2. If some chromosomes are in the reverse complement orientation to the reference, it is recommended to reorient them for clearer analysis later on, but this is **not required**. This can be done automatically using the `chromotools` module.
> 3. If certain accessions appear suspicious based on visual inspection, and you decide not to analyze them, create a file `FILE_ACC` that contains only the accessions you wish to analyze, with each accession listed on a separate line. Then, for all further analyses, use the flag `-accessions ${FILE_ACC}` in every command.

> ⚠️ **Warning:**  
> If you have modified the genome files after the preliminary mode, please **change** the `PATH_PROJECT` variable before building the alignment on new modified genomes.

## **`II`** Reference-Based mode

[Set the input and project paths](#/alignment_modes) before starting a new alignment.

This mode aligns all genomes to the reference genome. `REF_NAME` is the name of its file without the FASTA extension:
```shell
pannagram \
    -path_genomes ${PATH_GENOMES} \
    -path_project ${PATH_PROJECT} \
    -ref ${REF_NAME} \
    -cores 8
```

The result files are located here: 
```
${PATH_PROJECT}/
├── features/
|   └── alignments/
|       └── ref_*.h5      ← Resultant alignments are here
└── plots/
```

To extract features (e.g., SNPs) from the reference-based alignment, add `-ref ${REF_NAME}` to the `features` command.


## **`III`** Reference-Free mode

[Set the input and project paths](#/alignment_modes) before starting a new alignment.

This mode does **not require a reference genome**, you can simply run it as follows:

```shell
pannagram \
    -path_genomes ${PATH_GENOMES}\
    -path_project ${PATH_PROJECT} \
    -cores 8
```


Several genomes serve as temporary references, and their reference-based alignments are combined, so that the result does not depend on any of them.  
By default, two genomes are selected at random. There are two ways to change this:
- `-nref X` – the number of genomes to select.
- `-refs 'Name1,Name2,Name3'` – names of the genomes, without spaces. If the structure of your dataset is known, we recommend choosing genetically distant genomes.

The output files are located here: 
```
${PATH_PROJECT}/
├── features/
|   └── alignments/
|       └── pan_*.h5      ← Resultant alignments are here
└── plots/
```

The [features module](#/features) uses this alignment by default.


## Alignment files

The names of `ref_*.h5` files contain two numbers and the reference: `ref_<N>_<M>_<REF_NAME>.h5`, where
- `N` is the chromosome number of the query genome,
- `M` is the chromosome number of the reference genome.

In `pan_<N>_<N>.h5` files the numbers are the same: all `N`-th chromosomes are aligned together.

Files are in the HDF5 format. For every genome, the table `accs/<genome>` lists the aligned intervals with the columns:
- `pan.beg` – start in the pangenome coordinate,
- `acc.beg` – start in the genome, negative for the inverted orientation,
- `len` – length of the interval,
- `delta` – step of the genome coordinate, 
- `block` – ID of the synteny block.

In R, the alignment is read with the functions:
```R
library(pannagram)

file.aln <- "path_to_alignment_project/features/alignments/pan_1_1.h5"

h5AccNames(file.aln)                  # names of the genomes
h5IvlRead(file.aln, "name_genome")    # table of intervals
h5VecRead(file.aln, "name_genome")    # position of the genome in every pangenome position, 0 for gaps
```

### Alignments from earlier versions

Earlier versions stored alignments in another format, which `features` does not read. Convert the files, and then put them into `features/alignments/` instead of the old ones:
```bash
CONVERT=$(Rscript -e 'cat(system.file("utils/convert_h5.R", package = "pannagram"))')

Rscript ${CONVERT} --path.in ${PATH_PROJECT}/features/alignments/ \
                   --path.out ${PATH_PROJECT}/features/alignments_new/
```
