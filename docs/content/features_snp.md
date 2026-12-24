# SNPs and Diversity

Starting from a completed [reference-free alignment](#/alignment_modes/reference-free), generate consensus sequences, call SNPs and calculate diversity in one command. If you only need SNPs and consensus FASTA, use [the one-pass option](#/features_snp/consensus-and-snps-in-one-pass).

```bash
features -path_project ${PATH_PROJECT} -consensus -snp -snp_pi
```

Below is a detailed description of flags.

## SNP-Calling

After generating the consensus sequences (`-consensus`), SNPs can be called by running:
```bash
features -path_project ${PATH_PROJECT} -snp
```

Output `VCF` files are at `${PATH_PROJECT}/features/snp/`.  
Each file `snps_*_pangen.vcf` corresponds to a chromosome, positions are in the pangenome coordinate.  
To get SNPs also in the coordinates of a genome, add `-snp_acc <name_genome>`; the files are named `snps_*_<name_genome>.vcf`.

### Consensus and SNPs in one pass

If SVs are not needed, the consensus sequences and SNPs can be obtained faster, in one step:
```bash
features -path_project ${PATH_PROJECT} -seq_snp
```
The results are the same as with `-consensus -snp`, but the files `seq_*.h5` are not created.  
SV calling needs these files, so run `-consensus` before `-sv`.

To get the input for [SINGER](https://github.com/popgenmethods/SINGER), add `-snp_singer`:
```bash
features -path_project ${PATH_PROJECT} -seq_snp -snp_singer
```
The files `singer_*.vcf` contain biallelic positions without gaps, with haploid genotypes.

### In R

The same can be done in R with `getSNPs()`, see [SNP calling in R](#/library_snp).

## π-diversity

This option uses VCFtools and PLINK to estimate nucleotide diversity (π) per site and between genomes.
After generating the SNP VCF, use the following command:

```bash
features -path_project ${PATH_PROJECT} -snp_pi
```

#### Output Data

Files in `${PATH_PROJECT}/features/snp/`:  
`snps_*_pangen_output.sites.pi` – Per-site π-diversity calculated using [VCFtools](https://vcftools.sourceforge.net).   
`snps_*_pangen_dist.txt` – Pairwise π-diversity between genomes calculated using [Plink](https://www.cog-genomics.org/plink/).

#### Visual Output
Files in `${PATH_PROJECT}/plots/snp/`:  
`snps_*_pangen_output.sites.pi_smooth.pdf` – π-diversity along chromosomes (200 kb window)


Example:
<div style="width: 70%;">
<p align="left">
  <img src="images/snp_pi.png" alt="Nucleotide diversity along chromosomes" style="width:100%; object-fit:cover;"/>
</p>
</div>
