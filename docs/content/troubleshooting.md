# Troubleshooting

| Problem | What to check |
|---|---|
| An alignment stopped | [Repeat the same command](#/home_options/restart) if the inputs are unchanged. Check the [logs](#/home_options/logging). |
| Genomes, references, chromosome count or aligner changed | Use a new `PATH_PROJECT`. See [restart conditions](#/home_options/restart) and [aligner selection](#/alignment_options/aligner). |
| Genomes have different numbers of chromosomes | [Check chromosome correspondence](#/alignment_modes/preliminary). Review [chromosome selection](#/alignment_options/number-of-chromosomes) and [Chromotools](#/chromotools). |
| `features` cannot read an older alignment | See [conversion of earlier alignments](#/alignment_modes/alignments-from-earlier-versions). |
| No `seq_*.h5` after `-seq_snp` | Run [consensus generation](#/features_summary) with `-consensus` before [SV calling](#/features_sv). |
| No SV GFF files with `-ref` | Reference-based SV calling skips GFF output. Check [alignment restrictions](#/features/choose-the-alignment). |
| An annotation is missing | Check [lost_genes.txt](#/features_genes/reasons-in-lost-genes-txt) for annotation groups or [liftover parameters](#/library_liftover/parameters) for transfers in R. |

For a Pannagram issue, attach `${PATH_PROJECT}/.logs/` to your [GitHub report](https://github.com/iganna/pannagram/issues).
