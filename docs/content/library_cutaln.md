# Extracting Specific Regions from a Pangenome Alignment

The function `getRegion()` extracts a region from a pangenome alignment.  
The region is set by the chromosome, the accession and the coordinates in this accession:

```R
library(pannagram)

# Chromosome index
i.chr <- 1

# Accession (genome) name
acc <- "name_genome" 
# acc <- "pangenome"   # use this if coordinates are in pangenome coordinate

# Start and end positions of the region in the coordinate system of acc
pos.beg <- 10000
pos.end <- 20000

# Path to the project, the same as -path_project in pannagram
path.project <- "path_to_alignment_project/"
```

## Get the region sequences
To extract the multiple-sequence alignment for a selected genomic region:
```
region.mx <- getRegion(
  i.chr     = i.chr,
  acc       = acc,
  p.beg     = pos.beg,
  p.end     = pos.end,
  path.proj = path.project,
  mode      = "seq"          # ← type of output to return
)
```

The output is a character matrix where:
- Rows represent genomes (accessions)
- Columns represent alignment positions within the selected region

To visualize the extracted alignment:

```
msaplot(region.mx)
msadiff(region.mx)
```

To save as fasta:
```
region.seq <- mx2aln(region.mx)
writeFasta(region.seq, 'region_alignment.fasta')
```

## Get positions of all accessions in the region 
If instead of sequences you need a matrix of corresponding genomic positions, use `pos` mode:
```
region.pos <- getRegion(
  i.chr     = i.chr,
  acc       = acc,
  p.beg     = pos.beg,
  p.end     = pos.end,
  path.proj = path.project,
  mode      = "pos"          # ← type of output to return
)

```

## ...for Reference-Based Alignments

For reference-based alignments, specify the reference name in `ref.acc`.

```
region.mx.ref <- getRegion(
  i.chr     = i.chr,
  acc       = acc,
  p.beg     = pos.beg,
  p.end     = pos.end,
  path.proj = path.project,
  mode      = "seq",
  ref.acc   = "name_reference"   # ← reference genome
)
```

[Plot the extracted alignment](#/library_msaplot) · [Convert coordinates](#/library_liftover)

[R library overview](#/library) · [R function index](#/library/functions)
