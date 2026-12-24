# Pannagram

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE.md)
![R](https://img.shields.io/badge/R-%E2%89%A5%204.0-blue)
![install: conda](https://img.shields.io/badge/install-conda-green)
![Platform](https://img.shields.io/badge/platform-linux--64%20%7C%20osx--64%20%7C%20osx--arm64-lightgrey)

📖 [Documentation](https://iganna.github.io/pannagram/) · 📄 [Paper](https://doi.org/10.1101/2025.02.07.637071) · 🐛 [Issues](https://github.com/iganna/pannagram/issues)

Pannagram is a toolkit for building reference-free linear pangenome alignments and analyzing genomic polymorphisms.  
It consists of a command-line interface (CLI) for alignment construction, feature extraction, and sequence search, and an R library for downstream analysis and visualization.

[Install](https://iganna.github.io/pannagram/#/home_install) · [First run](https://iganna.github.io/pannagram/#/home_quick_start) · [Workshop](https://iganna.github.io/pannagram/#/workshop) · [Analyze a project](https://iganna.github.io/pannagram/#/features) · [R library](https://iganna.github.io/pannagram/#/library) · [Troubleshooting](https://iganna.github.io/pannagram/#/troubleshooting)

<img src="docs/images/pannagram_scheme.png" width="90%" alt="Pannagram framework overview">

## What's New

**Alignment**
- Whole genomes are aligned with FastGA by default; BLAST remains available (`-blast`).
- Long unaligned regions are aligned with a new heuristic aligner.
- Alignments are stored as intervals instead of single positions, which reduces memory and disk usage.
- Translocations are detected automatically.
- Restarting is more reliable: finished parts are kept, and the run stops if the input data have changed.

**Features**
- Inversion calling and plots (`-inv`, `-inv_plot`).
- Export of the pangenome graph in the GFA format (`-gfa`).
- Consensus and SNPs in one pass (`-seq_snp`), SNPs in the coordinates of any genome (`-snp_acc`), input for SINGER (`-snp_singer`).
- Consensus sequences of mobile element families with refined boundaries (`-sv_cons`).
- Gene annotation groups now include a correspondence table and projection of genes to every genome (`-annogroup`).

> ⚠️ Alignments created with earlier versions should be converted to the new format, see [Alignments from earlier versions](https://iganna.github.io/pannagram/#/alignment_modes/alignments-from-earlier-versions) in the documentation.

## Overview

Key capabilities:
- Reference-free pangenome alignment
- SNP, structural variant and inversion detection
- Mobile element family discovery
- Search for sequences in genomes
- Annotation liftover and gene correspondence between genomes
- Visualization and sequence analysis

The CLI provides four commands:
- `pannagram` – reference-free (or reference-based) whole-genome alignment
- `features` – extract SNPs, structural variants, inversions, mobile element families and annotation groups from an alignment
- `simsearch` – similarity search of sequences against sequence sets or whole genomes
- `chromotools` – filter sequences and rearrange chromosomes to match a common reference structure

## Requirements

- A Conda-compatible package manager: [conda](https://docs.conda.io/), [mamba](https://github.com/mamba-org/mamba), or [micromamba](https://github.com/mamba-org/mamba#micromamba)
- Linux (x86-64) or macOS (Intel and Apple Silicon)
- R ≥ 4.0 (installed automatically into the Conda environment)

Platform-specific details are in the [installation guide](https://iganna.github.io/pannagram/#/home_install).

## Quick Installation

Clone the repository and create the conda environment:

```bash
git clone https://github.com/iganna/pannagram.git
cd pannagram
conda env create -f pannagram.yml
conda activate pannagram
./user.sh
./verify_installation.sh  # Verify the successful installation
```

## Quick Start

Check the [input requirements](https://iganna.github.io/pannagram/#/home_input_data) before starting a new project. For a worked example with sample data, follow the [workshop](https://iganna.github.io/pannagram/#/workshop).

The typical workflow consists of two steps:
1. Build the pangenome alignment
2. Call genomic features from the alignment

Before running the example, set the following variables (preferably absolute paths) in the command line:

- `PATH_GENOMES` – directory containing input genome FASTA files
- `PATH_PROJECT` – directory where the project output will be stored

### Reference-Free Pangenome Alignment

Run the following command to perform a reference-free pangenome alignment:

```bash
pannagram  -path_genomes ${PATH_GENOMES} \
           -path_project ${PATH_PROJECT} \
           -cores 8
```

### Feature Calling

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

All results will be saved under `${PATH_PROJECT}` after both steps are complete:

```text
PATH_PROJECT/
├── features/     ← main analysis outputs
└── plots/        ← visualizations and figures
```

See [Output files](https://iganna.github.io/pannagram/#/home_output_data) for file names, formats and links to the analysis steps.


## Pannagram R Library

In your R session, load the library:
```R
library(pannagram)
```

Pannagram R library provides functions for:
- working with FASTA files
- annotation liftover
- extracting specific pangenome regions as multiple sequence alignments
- ORF finding and visualization
- dot plots
- multiple sequence alignment visualization
- pangenome plots

For detailed documentation, visit the [R library overview](https://iganna.github.io/pannagram/#/library).

## Contributing

Questions, bug reports, and feature requests are welcome via [GitHub Issues](https://github.com/iganna/pannagram/issues).
For building Pannagram from source, see the [developer guide](DEV_BUILD.md).

## Citation

If you use Pannagram, please cite:

- **Pannagram: unbiased pangenome alignment and Mobilome calling**  
  *Anna A. Igolkina et al.*, *bioRxiv*, 2025. [**Link**](https://doi.org/10.1101/2025.02.07.637071)

To explore Pannagram applications, we recommend:

- **A comparison of 27 *Arabidopsis thaliana* genomes and the path toward an unbiased characterization of genetic polymorphism**  
  *Anna A. Igolkina et al.*, *Nature Genetics*, 2025. [**Link**](https://doi.org/10.1038/s41588-025-02293-0)

## License

Pannagram is released under the [MIT License](LICENSE.md).

## Acknowledgements

**Development:** Anna A. Igolkina (lead) and Alexander Bezlepsky.

**Testing (first release):** Anna Glushkevich, Elizaveta Grigoreva, Jilong Ma, and Grégoire Bohl-Viallefond.

**Tools:** GNU Parallel — O. Tange (2018), *GNU Parallel 2018*, [10.5281/zenodo.1146014](https://doi.org/10.5281/zenodo.1146014).

**Alignment heuristic:** the heuristic aligner for long regions was developed with the use of a combination of approaches and references.

The latest improvements were made with the help of a large language model (LLM).
