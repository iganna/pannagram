# Installation

Pannagram is installed into its own Conda environment.  
Once this environment is activated, the following commands are available **from anywhere**:

```bash
pannagram
features
simsearch
chromotools
```

and the R library is loaded in R by `library(pannagram)`.

## Setup

```bash
git clone https://github.com/iganna/pannagram.git
cd pannagram
conda env create -f pannagram.yml
conda activate pannagram
./user.sh
./verify_installation.sh  # Verify the successful installation
```

The same commands work on Linux (x86-64) and macOS (Intel and Apple Silicon).  
Instead of [conda](https://docs.conda.io/projects/conda/en/latest/index.html), you can use [mamba](https://github.com/mamba-org/mamba) or [micromamba](https://github.com/mamba-org/mamba#micromamba); the examples below use Conda.

The script `./user.sh` installs the package into the active environment. After `git pull`, run it again to update Pannagram.

Look for `Pannagram has been installed successfully!` at the end of the verification output.

After verification, continue to [First run](#/home_quick_start) with your own genomes or follow the [workshop](#/workshop) with sample data.

## Alternative: Fully Pinned Environment (Linux)

`pannagram.yml` lets the package manager resolve dependencies for your platform.
If you need an exact, reproducible build on **Linux (x86_64)**, use `pannagram_pinned.yml`,
which lists every package with a fixed version and build.

Install it with flexible channel priority — a fully-pinned spec otherwise trips the
solver's strict channel-priority check with spurious conflicts:

```bash
CONDA_CHANNEL_PRIORITY=flexible conda env create -f pannagram_pinned.yml
conda activate pannagram
./user.sh
```

## Running RStudio Within the Environment

Make sure [RStudio Desktop](https://posit.co/download/rstudio-desktop/) is installed.

On macOS, start RStudio from within the activated environment:
```bash
conda activate pannagram
open -a RStudio
```

Optionally, you can create a shortcut alias for convenience. For example:
```bash
alias panR="conda activate pannagram && open -a RStudio"
```

## Install Pannagram in Active RStudio Session

While we recommend launching RStudio from the activated environment,  
you can also install **Pannagram** into an already running RStudio instance:

```R
setwd("<path to pannagram repo>")
source("install_in_rstudio.R")
```
