# Alignment Summary

To generate an alignment summary, run the following command:

```bash
features -path_project ${PATH_PROJECT} -synteny -consensus
```

Below is a detailed description of flags.

## Synteny Blocks

To get synteny blocks and visualize the alignment, run:
```bash
features -path_project ${PATH_PROJECT} -synteny
```

The plots `synteny_pan_*.pdf`, one per chromosome, are in `${PATH_PROJECT}/plots/synteny_pan/`:

<div style="width: 70%;">
<p align="left">
  <img src="images/panplot.png" alt="Genome correspondence along the pangenome" style="width:70%; object-fit:cover;"/>
</p>
</div>

Each row represents a genome.  
The alignment is colored relative to the bottom genome: black indicates the same orientation as in the first genome, while pink marks inversions.  
Gray shading serves as a grid to help visually trace correspondence across genomes.

## Consensus sequence of the Pangenome

To generate the consensus sequence for the pangenome, run the following command:
```bash
features -path_project ${PATH_PROJECT} -consensus
```

Results are in `${PATH_PROJECT}/features/consensus/`:
- `seq_cons_*.fasta` – consensus sequence of a chromosome,
- `seq_*.h5` – aligned sequences of all genomes, used by the next steps.
  
The consensus sequences include the complete aligned content of the pangenome, excluding only highly unaligned regions (e.g., centromeres or assembly gaps).  
The consensus sequences can be used as input for various downstream analyses, including visualization in the `IGV` browser or use in genome annotation pipelines ([EDTA](https://github.com/oushujun/EDTA), [Helixer](https://github.com/usadellab/Helixer), etc.).

## Pangenome graph (GFA)

To export the alignment as a graph, run the following command:
```bash
features -path_project ${PATH_PROJECT} -gfa
```

The file `pangen.gfa` is in `${PATH_PROJECT}/features/gfa/` and contains all chromosomes.  
It is in the [GFA 1.1](https://gfa-spec.github.io/GFA-spec/GFA1.html) format: segments (`S`), links (`L`) and a walk (`W`) of every genome in its own coordinates. The graph can be used in graph-based tools, e.g. [vg](https://github.com/vgteam/vg).

Neighbouring variants that split the genomes into the same groups form one bubble if the region between them is divergent:
- `-gfa_sim SIM` – a region is divergent if its similarity is below `SIM` % (default: 70).
- `-gfa_len LEN` – minimal length of a divergent region (default: 50).

[Choose another result](#/features) · [Plot the alignment in R](#/library_panplot)
