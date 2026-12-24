# Pannagram

Pannagram is a toolkit for building reference-free pangenome alignments and analyzing genomic polymorphisms: SNPs, structural variants, inversions and mobile element families.  
It comprises a command-line interface and an R library for downstream analysis and visualization, which are installed together.  
The code is available in the [GitHub repository](https://github.com/iganna/pannagram/).

## What do you want to do?

| Starting point | Where to go |
|---|---|
| I'm new to Pannagram | [Install & verify](#/home_install) · [First run](#/home_quick_start) · [Workshop with sample data](#/workshop) |
| I have genome assemblies | [Check input files](#/home_input_data) · [Choose an alignment mode](#/alignment) |
| I have a Pannagram project | [Choose an analysis](#/features) · [Explore the alignment in R](#/library/projects) |
| I have sequences | [Search for matches](#/simsearch) · [Plot sequences in R](#/library/sequences) |
| I need to interpret a result | [Output files](#/home_output_data) · [Coordinates](#/coordinates) |
| My run stopped | [Resume a run](#/home_options/restart) · [Troubleshooting](#/troubleshooting) |

<div style="width: 70%;">
<p align="center">
  <img src="images/pannagram_scheme.png" alt="Pannagram alignment and downstream analysis workflow" style="width:70%; object-fit:cover;"/>
</p>
</div>

[What’s new](#/changes) · [Command-line options](#/home_options) · [R function index](#/library/functions)

## Citation

If you use Pannagram, please cite:

- **Pannagram: unbiased pangenome alignment and Mobilome calling**  
  *Anna A. Igolkina et al.*, *bioRxiv*, 2025. [**Link**](https://doi.org/10.1101/2025.02.07.637071)

To explore Pannagram applications, we recommend:

- **A comparison of 27 *Arabidopsis thaliana* genomes and the path toward an unbiased characterization of genetic polymorphism**  
  *Anna A. Igolkina et al.*, *Nature Genetics*, 2025. [**Link**](https://doi.org/10.1038/s41588-025-02293-0)

## Acknowledgements

**Development:**
- Anna A. Igolkina - Lead Developer and Project Initiator
- Alexander D. Bezlepsky - Assistant

**Testing:**
- Anna Igolkina: Lead Tester
- Anna Glushkevich: Testing the alignment on _A. lyrata_ genomes
- Elizaveta Grigoreva: Testing the alignment on _A. thaliana_ and _A. lyrata_ genomes
- Jilong Ma: Testing the SV-graph on spider genomes
- Alexander Bezlepsky: Testing the Pannagram's functionality on Rhizobial genomes
- Gregoire Bohl-Viallefond: Testing the annotation converter on _A. thaliana_ alignment

**Utilities:**
- Parallel Processing Tool: O. Tange (2018): GNU Parallel 2018, ISBN 9781387509881, DOI [https://doi.org/10.5281/zenodo.1146014](https://doi.org/10.5281/zenodo.1146014).

**Alignment heuristic:** the heuristic aligner for long regions was developed with the use of a combination of approaches and references.

The latest improvements were made with the help of a large language model (LLM).
