# Output Structure and Results

The files in `${PATH_PROJECT}` depend on the [alignment mode](#/alignment) and the [steps you ran](#/features). Use the search field to look up part of a file name or follow the links below.

| File or directory | Produced by | Details |
|---|---|---|
| `pan_*.h5`, `ref_*.h5` | `pannagram` | [Alignment files](#/alignment_modes/alignment-files) |
| `seq_cons_*.fasta` | `-consensus` or `-seq_snp` | [Consensus](#/features_summary) |
| `snps_*_pangen.vcf` | `-snp` or `-seq_snp` | [SNP coordinates and diversity](#/features_snp) |
| `seq_sv_large.fasta`, `sv_pangen_pos.rds` | `-sv` | [SV sequences and tables](#/features_sv) |
| `sv_families_*.txt` | `-sv_families` | [Mobile element families](#/features_sv/families) |
| `pangen.gfa` | `-gfa` | [Pangenome graph](#/features_summary/gfa) |
| `inversions.txt` | `-inv` | [Inversions](#/features_inv) |
| `lost_genes.txt`, `projection.txt`, `pangen.gff` | `-annogroup` | [Annotation files](#/features_genes/output) |

## Project directory

```
./  
├── features/       ← main output data
├── plots/          ← visualizations and figures
├── .intermediate/  ← internal working files (hidden)
└── .logs/          ← per-step logs (hidden)
```

> 💡 **Note:**  
> Alignment file names include two numbers in the format `_N_M`, where:  
> - `N` represents the chromosome number of the **query genome**  
> - `M` represents the chromosome number of the **reference genome**.
>
> In reference-free results the numbers are the same: `_N_N`.


## Main Output Data in `features/`

This directory contains all processed data generated during the analysis.

```
features/
├── alignments/    ← Pangenome alignments
├── consensus/     ← Consensus pangenome sequences
├── gfa/           ← Pangenome graph
├── snp/           ← SNP-calls
├── sv/            ← Structural Variants (SVs) and Families of Mobile Elements
│   └── gff/       ← Annotation of SVs in every genome and pangenome coordinate
├── inversions/    ← Inversions
└── annotation/    ← Gene annotation groups
```

#### 1. Alignments — `alignments/`
  `pan_*.h5`: Reference-free pangenome alignments per chromosome.  
  `ref_*.h5`: Reference-based alignments per chromosome.  
  `synteny_*.h5`: Syntenic positions only.  
  `trans_*.h5`: Translocations; the list of them is in `features/trans_events.tsv`.  
  `extra1_*.h5`, `extra2_*.h5`: Alignments after the additional steps (`-extra`).

#### 2. Consensus Sequences — `consensus/`
  `seq_cons_*.fasta`: Consensus pangenome sequences where positions correspond to pangenome coordinates.  
  `seq_*.h5`: Aligned sequences of all genomes. Created by `-consensus`, omitted by `-seq_snp`.

#### 3. SNPs — `snp/`
  `snps_*_pangen.vcf`: SNP variant calls per chromosome.  
  `snps_*_pangen_output.sites.pi`: Per-site nucleotide diversity (π) calculated using [VCFtools](https://vcftools.sourceforge.net).  
  `snps_*_pangen_dist.txt`: π-diversity between genomes calculated using [Plink](https://www.cog-genomics.org/plink/).

#### 4. Structural Variants — `sv/`
Contains detected Structural Variants, their sequences, and Families of Mobile Elements.

- **Positions:**  
  `sv_pangen_pos.rds`: Positions in the pangenome, lengths and types of SVs  
  `sv_pangen_beg.rds`: Beginnings in every genome  
  `sv_pangen_end.rds`: Ends in every genome

- **Sequences:**  
  `seq_sv_large.fasta`: Large SVs (≥50 bp)  
  `seq_sv_short.fasta`: Short SVs (15–49 bp)  
  `seq_sv_large_orfs.fasta`: ORFs (≥100 aa) found in Large SVs

- **Families:**  
  `edges_families_*.txt`: edges of the Graph of Mobile Element Families (MEF). Each connected component of the graph represents a family.  
  `sv_families_*.txt`: table assigning SVs to their corresponding families.  
  `sv_families_cons_*.fasta`: consensus sequences of the families.  
  `sv_families_tsd_*.txt`: target site duplications of the families.

- **Annotations:**  
  `gff/`: path with GFF files annotating SVs in individual genomes and in the pangenome coordinates.

#### 5. Pangenome Graph — `gfa/`
  `pangen.gfa`: Graph in the GFA 1.1 format.

#### 6. Inversions — `inversions/`
  `inversions.txt`: Inversions and their orientation in every genome.  
  `inversions_complex.txt`: Junctions that are not explained by inversions.

#### 7. Gene Annotation — `annotation/`
  [All annotation files and column descriptions](#/features_genes/output)  
  `correspondence.txt`: Correspondence of genes between genomes.  
  `gff/`: Annotation of every genome with the genes projected from other genomes.


## Output Figures in `plots/`

This directory contains all plots data generated during the analysis.

```
plots/
├── snp/                   ← SNP-based π-diversity plots per chromosome
├── sv/                    ← Visualizations of SV-related statistics
├── inversions/            ← Synteny plots with inversions
├── synteny_ref/           ← Dot-plots of pairwise synteny between reference genomes and the rest
└── synteny_pan/           ← Pangenome synteny plots between genomes per chromosome
```

#### 1. SNP-based π-diversity — `snp/`
  `snps_*_pangen_output.sites.pi_smooth.pdf`: π-diversity along chromosomes using a 200 kb window.

#### 2. Statistics on SVs and SV Families — `sv/`

- **Statistics:**  
  `sv_pie_chart.pdf`: Pie chart showing the distribution of simple and complex SVs.  
  `sv_chr_minlen15_pangen.pdf`: Distribution of simple and complex SVs across chromosomes (SV length ≥ 15 nt).  
  `sv_freq_hist.pdf`: Histogram of SV counts versus presence frequency (number of genomes with the presence allele).  
  `sv_freq_hist_length_minlen15_abs.pdf`: Bar-plot of SV counts (length ≥ 15 nt) versus presence frequency, colored by SV length.  
  `sv_freq_hist_length_minlen15_norm.pdf`: Normalized bar-plot (to 1) of SV counts (length ≥ 15 nt) versus presence frequency, colored by SV length.

- **Families:**  
  `graph_*_families_colored.png`: Graph of SV Families colored by length of SVs. Every node - one place in the Pangenome.  
  `graph_*_families_labeled.png`: Graph of SV Families showing the labels of Families.  
  Both are saved only with `-plot_families`.

#### 3. Reference-based synteny — `synteny_ref/`

  `<NameRef>/<NameRef>-<NameQuery>.png`: Dot plots (one subfolder per reference genome) showing the synteny between the reference genome (Y-axis) and the query genome (X-axis).

#### 4. Pangenome representation — `synteny_pan/`
  `synteny_pan_*.pdf`: Reference-free Pangenome Synteny between all genomes per chromosome.

#### 5. Inversions — `inversions/`
  `inversions_chr*.png`: Pangenome Synteny with framed inversions.
