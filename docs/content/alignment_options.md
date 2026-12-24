# Extra Parameters for Alignment

## Genomes

- `-accessions <FILE_ACCESSIONS>` – align only the genomes listed in the file, one name per line.
- `-path_ref ${PATH_REF}` – folder with the reference genomes, if they are not in `PATH_GENOMES`.

> ⚠️ **Warning:**  
> All reference genomes must be located **either** in `PATH_GENOMES` **or** in `PATH_REF`,  
> but **not in both** simultaneously.

## Number of chromosomes

In reference-based and reference-free modes, by default the number of chromosomes is determined from the genome files, and it must be the same in all genomes.  
Otherwise, set it manually:

- `-nchr N` – use the first `N` sequences of every genome file.
- `-nchr_ref M` – number of chromosomes in the reference genomes, if it differs from `N`. It is used together with `-nchr`, in the preliminary and reference-based modes only.

## Chromosome-to-chromosome combinations

- `-one2one` – chromosomes are in the same order in all genomes and are aligned one-to-one.  
- `-all2all` – every chromosome is compared with every other one.
- `-combinations <FILE_COMB>` – only the pairs listed in the file. It has two columns without a header: chromosome numbers of the query genome and of the reference genome.

| Mode | Default | Alternative |
|---|---|---|
| Preliminary | `-all2all` | `-one2one` |
| Reference-based | `-one2one` | `-all2all` |
| Reference-free | `-one2one` | not allowed |

## Aligner

- `-fastga` – FastGA on whole genomes (default).
- `-blast` – BLAST of chromosome fragments.

A project keeps the aligner it was started with. To change the aligner, use another `PATH_PROJECT`.

## Similarity and search

| Option | Default | Meaning |
|---|---|---|
| `-p_ident` | 85 | Identity threshold, % |
| `-p_ident_gap` | 85 | Identity threshold in the gaps between syntenic blocks, % |
| `-word_size_gap` | 15 | BLAST word size in the gaps |
| `-max_len_gap` | 25000 | Maximal length of a gap aligned with MAFFT |
| `-part_len` | 1000 | Length of chromosome fragments, only with `-blast` |
| `-word_size` | 28 | BLAST word size for the fragments, only with `-blast` |
| `-include_repeats` | off | Keep repeats, which are filtered out by default |

## Steps

- `-extra` – additional steps that refine the long unaligned regions of the reference-free alignment.
- `-extra_aligner D|Dplus` – aligner for the long fragments: one pass (`D`, default) or with an additional refinement (`Dplus`).
- `-no_trans` – skip the translocation check.
- `-no_plot` – skip the pairwise synteny plots.
- `-keep_inter` – keep intermediate files, which are removed by default.
