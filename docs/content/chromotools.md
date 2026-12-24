# Chromotools

Chromotools prepares genomes for the alignment. It has two modes:

- **`I.`** filter sequences of the genome files by their names
- **`II.`** rearrange chromosomes to match a reference genome

## `I.` Filter sequences

This mode removes unnecessary sequences, e.g. plasmids or contigs, before the alignment:
```bash
chromotools \
  -genomes_in ${PATH_GENOMES} \
  -genomes_out ${PATH_GENOMES_FILTERED} \
  -remove "plasmid,contig"
```

Words are separated by commas and are searched in the sequence names. At least one of the options is used:
- `-remove` – remove sequences with these words.
- `-remain` – retain only sequences with these words.
- `-keep` – keep sequences with these words regardless of the other options.

## `II.` Rearrange chromosomes

This mode is used when chromosomes of the genomes do not correspond one-to-one, for example, when they are split, merged, inverted or placed in a different order.  
Such cases are visible on the plots of the preliminary alignment, see [Preliminary check](#/alignment_modes/preliminary).

First, run the preliminary alignment to the genome whose chromosomal structure should be used:
```bash
pannagram -pre \
          -path_genomes ${PATH_GENOMES} \
          -path_project ${PATH_PROJECT} \
          -ref ${REF_NAME} \
          -cores 8
```

Then create the rearranged genomes:
```bash
chromotools \
  -path_project ${PATH_PROJECT} \
  -genomes_out ${PATH_GENOMES_REARRANGED} \
  -rearrange \
  -cores 8
```

The output folder contains genomes with the chromosomes of the reference, and the tables `corresp_<genome>_to_<reference>.txt`, which describe how they were composed.

> ⚠️ **Warning:**  
> The project must contain only one reference genome. For the alignment of the rearranged genomes, use another `PATH_PROJECT`.

For example, Chromotools was used to convert the *Arabidopsis lyrata* chromosomal organization to match that of *Arabidopsis thaliana*.

[Check the prepared genomes](#/home_input_data) · [Choose an alignment mode](#/alignment)
