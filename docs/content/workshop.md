# Workshop

The workshop goes through the whole analysis: from downloading genomes to working with the alignment in R.  
Pannagram should be installed, see [Install & verify](#/home_install).

## 1. Download genomes

Specify the working directory and other paths:
```bash
PATH_BASE="<absolute path>/"

PATH_GENOMES="${PATH_BASE}genomes/"
PATH_PROJECT="${PATH_BASE}alignment/"
FILE_ACCESSIONS="${PATH_BASE}accessions.txt"
mkdir -p ${PATH_GENOMES}
```

Create the file `${FILE_ACCESSIONS}` with GenBank IDs, one per line. A list for *E. coli* is in [Test dataset](#/home_input_data/test-dataset).

Download the genomes:
```bash
cd ${PATH_BASE}
git clone https://github.com/iganna/poputils.git
cd poputils/genomes
./genbank_download_list.sh -f ${FILE_ACCESSIONS} -p ${PATH_GENOMES}
```

## 2. Check the genomes in the preliminary mode

Choose a reference genome (one ID from `${FILE_ACCESSIONS}`), and run the preliminary alignment in a separate project:
```bash
REF_NAME="<reference genome>"

pannagram -pre \
          -path_genomes ${PATH_GENOMES} \
          -path_project ${PATH_BASE}alignment_pre/ \
          -ref ${REF_NAME} \
          -cores 8
```

Look at the dot plots in `${PATH_BASE}alignment_pre/plots/synteny_ref/${REF_NAME}/`: chromosomes of the genomes should correspond to each other.

## 3. Build the reference-free alignment

Check that the first sequence in each assembly is the chromosome you want to align. Bacterial assemblies may contain plasmids, so only the first sequence of every genome is used (`-nchr 1`):
```bash
pannagram -path_genomes ${PATH_GENOMES} \
          -path_project ${PATH_PROJECT} \
          -nchr 1 \
          -cores 8
```

## 4. Extract features

```bash
features -path_project ${PATH_PROJECT} \
         -synteny -consensus -snp \
         -sv -sv_families -plot_families \
         -cores 8
```

The main results:
```
alignment/
├── features/
│   ├── alignments/
│   │   └── pan_1_1.h5
│   ├── consensus/
│   │   └── seq_cons_1_1.fasta
│   ├── snp/
│   │   └── snps_1_1_pangen.vcf
│   └── sv/
│       ├── gff/
│       ├── seq_sv_large.fasta
│       ├── sv_pangen_pos.rds
│       └── sv_families_85_85.txt
└── plots/
    ├── sv/
    │   ├── graph_*_families_colored.png
    │   ├── graph_*_families_labeled.png
    │   └── sv_*.pdf
    └── synteny_pan/
        └── synteny_pan_1_1.pdf
```

All files are described in [Output files](#/home_output_data).

## 5. Work with the alignment in R

Open R in the same environment and set the paths:
```R
library(pannagram)

path.project <- "<path to the project>"
path.analysis <- file.path(path.project, "analysis/")
dir.create(path.analysis, showWarnings = FALSE)
```

### Extract a region

```R
aln.seq <- getRegion(path.proj = path.project,
                     i.chr = 1,
                     acc = "<genome name>",
                     p.beg = 1000,
                     p.end = 1500)

p.nucl <- msaplot(aln.seq)
p.diff <- msadiff(aln.seq)

savePDF(p.nucl, path = path.analysis, name = "msa_nucl", width = 7, height = 5)
savePDF(p.diff, path = path.analysis, name = "msa_diff", width = 7, height = 5)

writeFasta(mx2aln(aln.seq), file.path(path.analysis, "msa_region.fasta"))
```

### Transfer an annotation to another genome

This optional step requires a GFF annotation for the source genome. See [coordinate conversion and liftover](#/library_liftover). Chromosome names in the annotation should end with `_Chr<number>`:
```R
gff1 <- read.table("<annotation.gff>", sep = "\t", quote = "", comment.char = "#")

# Annotations from NCBI: keep the main chromosome and rename it
gff1 <- gff1[gff1$V1 == gff1$V1[1], ]
gff1$V1 <- paste0(gff1$V1, "_Chr1")

gff2 <- gff2gff(path.proj = path.project,
                acc1 = "<genome with the annotation>",
                acc2 = "<another genome>",
                gff1 = gff1,
                exact.match = FALSE)

writeGFF(gff2, file.path(path.analysis, "annotation_genome2.gff"))
```

## 6. Search for SVs in genomes

Return to the shell where you set the paths in step 1. This step uses [simsearch](#/simsearch).

```bash
simsearch -in_seq ${PATH_PROJECT}features/sv/seq_sv_large.fasta \
          -on_path ${PATH_GENOMES} \
          -out ${PATH_BASE}simsearch/ \
          -cores 8
```

The number of copies of every SV in every genome is in `${PATH_BASE}simsearch/total_counts_85_85.txt`.
