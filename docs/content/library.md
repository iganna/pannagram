# Pannagram R Library

The Pannagram R library provides key functions and tools for analyzing genome alignments, sequences and structural variants (SVs).  
It also includes visualization functions, each returning a [ggplot2](https://ggplot2.tidyverse.org) object as output.

The Pannagram R library is installed automatically when the Pannagram environment is installed.  
To load the library, simply run in R/Rstudio:

```r
library(pannagram)
```


## Standalone sequences

Use these guides with your own sequences or the linked example files.

- [Read FASTA, convert sequences and save figures](#/library_functions)
- [Compare sequences with dotplots](#/library_dotplot)
- [Find and plot open reading frames](#/library_orffinder)
- [Plot a multiple sequence alignment](#/library_msaplot)

## Pangenome analysis

Use the project directory you passed to `-path_project`. If you need a project, start with the [workshop](#/workshop).

- [Plot the pangenome or compare genomes](#/library_panplot)
- [Convert positions, BED intervals and GFF annotations](#/library_liftover)
- [Extract sequences or positions for a region](#/library_cutaln)
- [Call SNPs from consensus files](#/library_snp)
- [Explore mobile element families or build a graph from sequences](#/library_family)

## R function index

The links below cover the examples in these guides. Use `?function_name` in R for the full help page.

| Functions | Guide |
|---|---|
| `aln2mx`, `aln2pos`, `mx2aln`, `mx2pos`, `nt2seq`, `revCompl`, `seq2nt` | [Sequence conversion](#/library_functions/sequence-and-alignment-conversion-functions) |
| `bed2bed`, `gff2gff`, `pos2pos` | [Liftover](#/library_liftover) |
| `dotgrid`, `dotplot`, `dotprot`, `dotself` | [Dotplots](#/library_dotplot) |
| `gcContent`, `mx2cons`, `mx2profile`, `ntplot` | [Nucleotide content](#/library_functions/nucleotide-content) |
| `getGraphFromNestedness`, `graphplot`, `readGraph` | [Families](#/library_family) |
| `getRegion` | [Regions](#/library_cutaln) |
| `getSNPs` | [SNPs](#/library_snp) |
| `msadiff`, `msaplot` | [Alignment plots](#/library_msaplot) |
| `orfFinder`, `orfplot` | [ORFs](#/library_orffinder) |
| `pangrowth`, `panplot`, `syntenyplot` | [Pangenome plots](#/library_panplot) |
| `readFasta`, `writeFasta` | [FASTA](#/library_functions/read-and-write-fasta) |
| `savePDF`, `savePNG` | [Save figures](#/library_functions/save-figures) |
