# Work with Mobile Element Families (MEF)

This section describes how to work with the graph of nestedness built on Structural Variants (SVs), where MEF are the connected components.

## 1. Families found by `features`

After [identifying families](#/features_sv/families) with `features -sv_families`, read the final graph and the families from the project:

```R
library(pannagram)

path.project <- "path_to_alignment_project/"

graph <- readGraph(path.project)
head(graph$edges)     # edges: the SV in the first column is nested in the SV in the second one
head(graph$sv.fam)    # SVs and their families

# Plot the graph colored by length of SVs, with the labels of families
graphplot(graph$edges, graph$sv.fam)
```

If the families were built with other cutoffs on similarity and coverage, specify them: `readGraph(path.project, sim.cov = "80_80")`.

## 2. Build a graph from any sequences

A graph can be built from a subset of SVs or any other sequences of interest.

First, compare the sequences with each other by the `simsearch` module:

```bash
simsearch -in_seq sequences.fasta \
          -on_seq sequences.fasta \
          -sim 80 -cov 80 \
          -out simsearch_80_80
```

The output file `simsearch_80_80/sequences_80_80.txt` has one row per pair of similar sequences:
```
           name.query         name.target strand length.query length.target coverage.query coverage.target
1 SVgr_1_id_0004|1349  SVgr_1_id_0169|324      -         1349           324      0.2105263       0.8765432
2 SVgr_1_id_0004|1349 SVgr_1_id_0594|1349      +         1349          1349      0.9933284       0.9933284
3 SVgr_1_id_0004|1349 SVgr_1_id_0764|1349      +         1349          1349      1.0000000       1.0000000
4  SVgr_1_id_0036|119   SVgr_1_id_0089|72      +          119            72      0.5126050       0.8472222
```

- **coverage.query** – fraction of the query covered by the target
- **coverage.target** – fraction of the target covered by the query

For all large SVs of a project, the same table is already in `${PATH_PROJECT}/features/sv/nestedness_sv_large_85_85.txt`.

Then get the edges of the graph and plot it:

```R
library(pannagram)

nestedness <- read.table("simsearch_80_80/sequences_80_80.txt", header = TRUE)

# Filter sequences by length, if needed
min.len <- 200
nestedness <- nestedness[nestedness$length.query >= min.len & 
                         nestedness$length.target >= min.len, ]

# Edges: the first sequence is nested in the second one
edges <- getGraphFromNestedness(nestedness, cov.cutoff = 80)

graphplot(edges)
```

`graphplot()` colors sequences by the length, which is taken from the end of the name after `|`, as in names of SVs.

> 💡 **Note:**  
> This graph is not cleaned: different families can be connected through chimeric or nested elements.  
> The step `features -sv_families` removes such connections.

[R library overview](#/library) · [R function index](#/library/functions)
