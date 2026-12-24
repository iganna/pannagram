# What's New

**Alignment**
- Whole genomes are aligned with FastGA by default; BLAST remains available (`-blast`).
- Long unaligned regions are aligned with a new heuristic aligner.
- Alignments are stored as intervals instead of single positions, which reduces memory and disk usage.
- Translocations are detected automatically.
- Restarting is more reliable: finished parts are kept, and the run stops if the input data have changed.

**Features**
- Inversion calling and plots (`-inv`, `-inv_plot`).
- Export of the pangenome graph in the GFA format (`-gfa`).
- Consensus and SNPs in one pass (`-seq_snp`), SNPs in the coordinates of any genome (`-snp_acc`), input for SINGER (`-snp_singer`).
- Consensus sequences of mobile element families with refined boundaries (`-sv_cons`).
- Gene annotation groups now include a correspondence table and projection of genes to every genome (`-annogroup`).

> ⚠️ Alignments created with earlier versions should be converted to the new format, see [Alignments from earlier versions](#/alignment_modes/alignments-from-earlier-versions).
