# Choose an alignment mode

[Check the input assemblies](#/home_input_data) before starting. Choose the command for your goal. You can run reference-free alignment directly.

| Goal | Mode | Options |
|---|---|---|
| Check chromosome correspondence | [Preliminary](#/alignment_modes/preliminary) | `-pre -ref NAME` |
| Align to one genome | [Reference-based](#/alignment_modes/reference-based) | `-ref NAME` |
| Build a common pangenome coordinate system | [Reference-free](#/alignment_modes/reference-free) | Default. Use `-refs` to choose temporary references |

For mobile element families, use the reference-free alignment. See [analysis options](#/features) for restrictions with `-ref`.

[Set project paths](#/alignment_modes) · [Alignment parameters](#/alignment_options) · [Read alignment files](#/alignment_modes/alignment-files)

## How the modes are related

The command `pannagram` builds a linear pangenome alignment.  
Alignments are performed on a per-chromosome basis.  
Being linear, this alignment also accounts for inversions and translocations within a single chromosome.  

The alignment can be built in three modes:

- **`I` Preliminary** – builds only a skeleton alignment to visually check the correspondence between aligned genomes.  
- **`II` Reference-based** – aligns all genomes to a chosen reference genome.  
- **`III` Reference-free** – creates a pangenome alignment independent of any reference genome.

Each mode builds upon the previous one: the reference-based alignment extends the preliminary one, and the reference-free alignment combines several reference-based alignments:

<div style="width: 70%;">
<p align="center">
  <img src="images/scheme_pipeline.png" alt="Preliminary, reference-based and reference-free alignment stages" style="width:70%; object-fit:cover;"/>
</p>
</div>

The scheme shows the logic of the pipeline; the aligners behind it are:

- **Whole genomes** (`I`) – FastGA by default, or BLAST with the flag `-blast`.
- **Gaps between syntenic blocks** (`II`) – BLAST.
- **Regions that remain unaligned** (`III`) – MAFFT for short fragments and the Pannagram heuristic aligner for long ones.

At the end, the reference-free alignment is checked for translocations.

🤝 **Suggestions** for the alignment pipeline are welcome: please contact Anna Igolkina via [email](mailto:igolkinaanna11@gmail.com).
