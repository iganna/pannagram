# Command-line options

| Command | Options and examples |
|---|---|
| `pannagram` | [Modes](#/alignment) · [Alignment parameters](#/alignment_options) · [Restart](#/home_options/restart) · [Logging](#/home_options/logging) |
| `features` | [Steps and dependencies](#/features) |
| `chromotools` | [Filter or rearrange chromosomes](#/chromotools) |
| `simsearch` | [Search modes and parameters](#/simsearch) |

## Common options

These options are shared by the command-line modules.

- `-h` – show help with all options.
- `-cores N` – number of CPU cores for parallel processing (default: 1).

The options below are for the `pannagram` command.

## Restarting Interrupted Processes

If the run is interrupted or stops unexpectedly, run **the same command again**: it continues from the step where it stopped.  
To switch the [aligner](#/alignment_options/aligner), use a new project directory.
If the genomes, the references or the number of chromosomes have changed since then, Pannagram stops; use another `PATH_PROJECT` in this case.

> 🧨 **Risky Tips:** You can manually specify the steps to execute.  
> But this is **not recommended** unless you are sure you need to do so.
> - Start at step `N`: use `-s N`.
> - Run only step `N`: use `-s N -one_step`.
> - Run from step `N` to `M`: use `-s N -e M`.
>
> Finished parts of the steps are kept and skipped. To remove them and compute the steps anew, add the `-cleanup` flag.

## Logging

Everything is written into the log files. The option `-log` (also in `features`) sets what is shown in the command line:

- `-log 0`: only errors.
- `-log 1`: names of the steps and warnings (default).
- `-log 2`: progress within the steps.
- `-log 3`: everything; works only with `-cores 1`.

If Pannagram encounters any issues, please attach the `${PATH_PROJECT}/.logs/` folder to your report in [GitHub Issues](https://github.com/iganna/pannagram/issues).

[Troubleshooting](#/troubleshooting)
