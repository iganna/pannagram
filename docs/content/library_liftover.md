# Coordinate Conversion and Liftover

The pangenome alignment links the corresponding positions of accessions (genomes), so coordinates can be converted between them.

The Pannagram R library provides three functions for performing coordinate conversion and liftover:

- **`gff2gff()`** – converts GFF annotations between accessions 
- **`bed2bed()`** – converts BED intervals between accessions  
- **`pos2pos()`** – converts individual genomic positions between accessions


## ⚠️ When Conversion/Liftover Is Not Possible

The pangenome alignment does not contain all genomic positions from every accession:

1. Centromeric and other highly repetitive regions, where homology is often impossible to find.
2. Regions at the boundaries of inversions, the so-called scars.

For an unaligned interval boundary, see `exact.match` below. For gene annotation groups across a project, see [Gene annotation groups](#/features_genes).

## Parameters

All of the functions mentioned above share a common set of parameters:

- **path.proj** – the path to the project directory
- **acc1** – the name of the accession *from which* coordinates are converted  
  (or `"pangenome"` when using pangenome coordinates)
- **acc2** – the name of the accession *to which* coordinates are converted  
  (or `"pangenome"` when converting to pangenome coordinates)
- **s.chr** – chromosome name pattern. With the default `s.chr = "_Chr"`, the expected format is `*_ChrX`, where **X** is the chromosome number, e.g. `genome1_Chr1`.  
  For names like `Chr1`, use `s.chr = "Chr"`
- **ref.acc** – the name of the reference genome, **only** if the alignment is reference-based
- **exact.match** – what to do when an end of a region is not aligned:  
  `TRUE` (**Default**) – the region is skipped  
  `FALSE` – the end is moved inwards to the nearest aligned position


## 1. gff2gff

This function lifts over genomic annotations in [GFF format](https://en.wikipedia.org/wiki/General_feature_format) from one accession to another.


```R
# Load the library
library(pannagram)

# Define variables
path.to.alignment <- 'path_to_alignment_project/'
acc1 <- 'name_genome1'
acc2 <- 'name_genome2'

# Read annotation
gff1 <- read.table('file_annotation_genome1.gff', sep = '\t', quote = '')

# Liftover
gff2 <- gff2gff(
    path.proj = path.to.alignment,
    acc1 = acc1,
    acc2 = acc2,
    gff1 = gff1
)

writeGFF(gff2, 'file_annotation_genome2.gff')

```

## 2. bed2bed

This function lifts over intervals in [BED format](https://en.wikipedia.org/wiki/BED_(file_format)) from one accession to another.  
The table must have six columns: chromosome, start, end, name, score and strand.

```R
# Read BED intervals
bed1 <- read.table('file_regions_genome1.bed')

# Liftover
bed2 <- bed2bed(
    path.proj = path.to.alignment,
    acc1 = acc1,
    acc2 = acc2,
    bed1 = bed1
)

```

## 3. pos2pos

This function converts individual genomic positions between accessions.  
It accepts a data frame with the following three columns:

- **chrom** — chromosome name  
- **pos** — genomic position  
- **info** — optional annotation or identifier (returned in the output)

```R
pos1 <- data.frame(
    chrom = c("genome1_Chr1", "genome1_Chr3"),
    pos   = c(12345, 98765),
    info  = c("geneA", "markerB")
)

# Convert positions between genomes
pos2 <- pos2pos(
    path.proj = path.to.alignment,
    acc1 = acc1,
    acc2 = acc2,
    pos1 = pos1
)
```

[R library overview](#/library) · [R function index](#/library/functions)
