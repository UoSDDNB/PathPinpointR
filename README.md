
<!-- README.md is generated from README.Rmd. Please edit that file -->

# PathPinpointR

[![GitHub R package
version](https://img.shields.io/github/r-package/v/UoSDDNB/PathPinpointR)](https://github.com/UoSDDNB/PathPinpointR)
[![License:
GPL-3](https://img.shields.io/badge/License-GPL--3-blue.svg)](LICENSE.md)
[![DOI](https://img.shields.io/badge/DOI-10.64898%2F2026.04.21.715327-blue)](https://doi.org/10.64898/2026.04.21.715327)

PathPinpointR (PPR) predicts where single-cell RNA-seq samples sit along
a reference trajectory. Given a reference, such as a developmental time
course, and one or more query samples, it estimates how far each sample
has progressed along that trajectory.

## How it works

1.  **Build a reference.** Order the cells of a reference dataset along
    a trajectory (pseudotime), for example with
    [Slingshot](https://bioconductor.org/packages/slingshot/).
2.  **Find switching genes.** Use
    [GeneSwitches](https://github.com/SGDDNB/GeneSwitches) to find
    *switching genes*: genes that turn on or off at a specific point
    along the reference trajectory.
3.  **Place each cell.** For each cell in a sample, PPR checks which
    switching genes are on and which are off. Each gene’s state is
    consistent with only part of the trajectory (before or after its
    switch), and PPR scores every position by how many genes agree with
    it.
4.  **Place the sample.** The scores of all the cells in a sample are
    combined to give the sample’s predicted position on the trajectory.

PPR also helps you choose how many switching genes to use
(`precision()`) and test how accurately the reference can place its own
cells (`accuracy_test()`).

### Assumptions

- Each sample lies on the chosen reference trajectory.
- Each sample comes from a distinct part of the trajectory. A sample
  whose cells are spread evenly across the whole trajectory will be
  placed near its centre.

## Installation

### Option 1: conda (recommended)

The easiest way to set up PathPinpointR is with conda, which manages
most dependencies for you.

1.  Create the conda environment from the provided `environment.yml`
    file:

``` bash
conda env create -f environment.yml
```

2.  Activate the environment:

``` bash
conda activate pathpinpointr
```

3.  Install the Bioconductor package that is not available through
    conda:

``` bash
Rscript -e "BiocManager::install('DelayedMatrixStats')"
```

4.  Install GeneSwitches from GitHub:

``` bash
Rscript -e "devtools::install_github('SGDDNB/GeneSwitches')"
```

5.  Install PathPinpointR:

``` bash
Rscript -e "devtools::install_github('UoSDDNB/PathPinpointR')"
```

The conda environment includes R, the CRAN and Bioconductor dependencies
(including Seurat, SingleCellExperiment, slingshot and monocle), and the
build tools needed to install packages from source.

### Option 2: manual installation

Install the required CRAN and Bioconductor packages, then GeneSwitches:

``` r
required_packages <- c("SingleCellExperiment", "Biobase", "fastglm", "ggplot2",
                       "monocle", "plyr", "RColorBrewer", "ggrepel", "ggridges",
                       "gridExtra", "devtools", "mixtools", "Seurat",
                       "parallel", "RColorBrewer", "slingshot",
                       "DelayedMatrixStats")

# for packages installed from CRAN
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

# for packages installed from Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) BiocManager::install(new_packages)

# for package "GeneSwitches"
devtools::install_github("SGDDNB/GeneSwitches")
```

Then install PathPinpointR:

``` r
devtools::install_github("UoSDDNB/PathPinpointR")
```

> **Windows users:**
> [Rtools](https://cran.r-project.org/bin/windows/Rtools) is required to
> install PathPinpointR and GeneSwitches from source.

> **GeneSwitches version:** the tutorials are written for GeneSwitches
> 1.0.0, which is what `install_github("SGDDNB/GeneSwitches")` installs.

### Development version

The commands above install the latest stable release (the `master`
branch). To try the latest changes, install from the `develop` branch
instead:

``` r
devtools::install_github("UoSDDNB/PathPinpointR@develop")
```

## Quick start

This is an **outline** of the main steps, to show how the functions fit
together. It is not a complete, runnable example: see the
[tutorials](#tutorials) for that.

``` r
library(PathPinpointR)
library(GeneSwitches)

# reference_sce: a SingleCellExperiment of the reference, with expression in
#   assays(reference_sce)$expdata and pseudotime in colData(reference_sce)$Pseudotime
# sample_sce: a SingleCellExperiment of a sample, with expression in
#   assays(sample_sce)$expdata

# 1. Find switching genes in the reference (GeneSwitches)
reference_sce <- binarize_exp(reference_sce, fix_cutoff = TRUE, binarize_cutoff = 1)
reference_sce <- find_switch_logistic_fastglm(reference_sce, downsample = TRUE)

# 2. Choose how many switching genes to use, then keep the best ones
precision(reference_sce)
switching_genes <- filter_switchgenes(reference_sce, allgenes = TRUE,
                                      r2cutoff = 0, topnum = 100)

# 3. Predict the sample's position on the trajectory
sample_sce <- reduce_counts_matrix(sample_sce, switching_genes)
sample_sce <- binarize_exp(sample_sce, fix_cutoff = TRUE, binarize_cutoff = 1)
sample_ppr <- predict_position(sample_sce, switching_genes)

# 4. Plot the sample against the reference, grouped by a colData label
ppr_vioplot(sample_ppr, reference_sce, ident = "time")
```

## Tutorials

| Tutorial | What it covers |
|----|----|
| [Synthetic data](synthetic-tutorial.md) | **Start here.** The complete workflow on a small simulated dataset, where the true answer is known. |
| [Epiblast data](epiblast-tutorial.md) | The workflow on real data: placing two samples on a reference trajectory of epiblast development. |
| [Building a trajectory](trajectoryTutorial.Rmd) | *Work in progress.* How to build your own reference trajectory from public data. |

## Citation

If you use PathPinpointR in your work, please cite:

> Nicholas, M. T., Mehta, D., Ouyang, J. F., Dawoud, A., Ellison, C.,
> Westendorf, J., Green, L., Skipp, P., & Rackham, O. J. L. (2026).
> PathPinpointR: Predicting the progression of sc-RNAseq samples through
> reference trajectories. *bioRxiv*.
> <https://doi.org/10.64898/2026.04.21.715327>

``` bibtex
@article{Nicholas_2026,
  title     = {PathPinpointR: Predicting the progression of sc-RNAseq samples through reference trajectories},
  author    = {Nicholas, Moi T. and Mehta, Disha and Ouyang, John F. and Dawoud, Ahmed and Ellison, Charlotte and Westendorf, Juri and Green, Luke and Skipp, Paul and Rackham, Owen J. L.},
  journal   = {bioRxiv},
  year      = {2026},
  doi       = {10.64898/2026.04.21.715327},
  url       = {https://doi.org/10.64898/2026.04.21.715327}
}
```

Citation details are also available in [`CITATION.cff`](CITATION.cff).

## Getting help and contributing

- **Questions and bugs:** please open an
  [issue](https://github.com/UoSDDNB/PathPinpointR/issues).
- **Contributing:** create a branch from `develop` and open a pull
  request into `develop`. The `master` branch is only updated with
  stable releases.

## License

PathPinpointR is released under the [GPL-3 license](LICENSE.md).
