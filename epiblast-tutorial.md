
<!-- epiblast-tutorial.md is generated from epiblast-tutorial.Rmd. Please edit that file -->

# PathPinpointR tutorial: epiblast data

This tutorial runs the complete PathPinpointR (PPR) workflow on real
single-cell RNA-seq data. The reference is a time course of human
epiblast development, from day 5 to day 19. Using it, we predict the
developmental position of two query samples, **LW120** and **LW122**.

For an overview of PathPinpointR and its assumptions, see the
[README](README.md). If you are new to PPR, start with the
[synthetic-data tutorial](synthetic-tutorial.md), which uses a smaller,
simulated dataset.

### What you will do

1.  Install and load the required packages.
2.  Download the example data and look at the reference.
3.  Convert the data to `SingleCellExperiment` objects.
4.  Order the reference cells along the trajectory (pseudotime) with
    [Slingshot](https://bioconductor.org/packages/slingshot/).
5.  Identify switching genes in the reference with
    [GeneSwitches](https://github.com/SGDDNB/GeneSwitches).
6.  Choose how many switching genes to use.
7.  Measure how accurately PPR predicts positions on the reference.
8.  Predict the position of each sample on the trajectory and visualise
    the results.

> **Note:** two steps, binarizing the reference and fitting the
> switching genes, can take tens of minutes to run.

## 1. Set up

### Install the required packages

Run the following code once. It installs any missing CRAN and
Bioconductor packages, then GeneSwitches:

``` r
required_packages <- c("SingleCellExperiment", "Biobase", "fastglm", "ggplot2",
                       "monocle", "plyr", "RColorBrewer", "ggrepel", "ggridges",
                       "gridExtra", "devtools", "remotes", "mixtools", "Seurat",
                       "parallel", "RColorBrewer", "slingshot",
                       "DelayedMatrixStats")

# Install any missing packages that are available from CRAN
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

# Install any remaining packages from Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) BiocManager::install(new_packages)

# Install GeneSwitches from GitHub
devtools::install_github("SGDDNB/GeneSwitches")
```

Then install PathPinpointR:

``` r
devtools::install_github("UoSDDNB/PathPinpointR")
```

> **Windows users:**
> [Rtools](https://cran.r-project.org/bin/windows/Rtools) is required to
> install PathPinpointR and GeneSwitches from source.

> **GeneSwitches version:** this tutorial is written for GeneSwitches
> 1.0.0, which is what `install_github("SGDDNB/GeneSwitches")` installs.

> [!TIP]
> **Alternative install using conda**
>
> The provided `environment.yml` sets up R with most dependencies.
> Run these **bash** commands in a terminal (not in R):
>
> ```bash
> conda env create -f environment.yml
> conda activate pathpinpointr
> Rscript -e "BiocManager::install('DelayedMatrixStats')"
> Rscript -e "devtools::install_github('SGDDNB/GeneSwitches')"
> Rscript -e "devtools::install_github('UoSDDNB/PathPinpointR')"
> ```

### Load the packages

``` r
library(PathPinpointR)
library(Seurat)
library(ggplot2)
library(SingleCellExperiment)
library(slingshot)
library(RColorBrewer)
library(GeneSwitches)
```

## 2. Load the data

### Download the example data

`get_example_data()` downloads three Seurat objects into your current
working directory. Files that are already there are skipped.

| File | Contents |
|----|----|
| `reference.rds` | The reference: an integrated blastocyst dataset combining 8 studies, filtered to epiblast cells and downsampled. Each cell’s day of development is stored in the `time` column. |
| `LW120.rds` | Query sample LW120. |
| `LW122.rds` | Query sample LW122. |

``` r
# Download the example data to the working directory
get_example_data()

# Load the reference
reference_seu <- readRDS("./reference.rds")
# Load the two query samples into a list
samples_seu <- lapply(c("./LW120.rds", "./LW122.rds"), readRDS)
# Name the samples
names(samples_seu) <- c("LW120", "LW122")
```

### View the reference

Plot the reference UMAP, colouring each cell by its day of development:

``` r
DimPlot(object = reference_seu,
        reduction = "umap",
        group.by = "time",
        label = TRUE) +
  ggtitle("Reference")
```

<img src="./man/figures/EPI-reference-dim-plot.png" alt="" width="100%" />

The cells form a continuous path from day 5 (right) to days 16–19
(bottom left). Some labels group cells from more than one day, for
example `D11.D12` and `D16.D19`.

## 3. Convert to SingleCellExperiment objects

GeneSwitches works on `SingleCellExperiment` objects rather
than Seurat objects. For the reference, we copy across the RNA counts
(stored as `expdata`, the name GeneSwitches expects), the cell metadata
and the UMAP. For each sample, only the counts are needed.

``` r
reference_sce    <- SingleCellExperiment(assays = list(expdata = reference_seu@assays$RNA$counts))
colData(reference_sce) <- DataFrame(reference_seu@meta.data)
reducedDims(reference_sce)$UMAP <- reference_seu@reductions$umap@cell.embeddings

# Create an empty list to hold the sample SingleCellExperiment objects
samples_sce <- list()
# Loop through each Seurat object in the list of samples
for (i in seq_along(samples_seu)){
  # Convert the sample to a SingleCellExperiment object and add it to the list
  samples_sce[[i]] <- SingleCellExperiment(assays = list(expdata = samples_seu[[i]]@assays$RNA$counts))
}
# Keep the sample names from the Seurat list
names(samples_sce) <- names(samples_seu)
```

## 4. Build the reference trajectory

### Infer pseudotime with Slingshot

Slingshot fits a trajectory through the reference clusters and gives
each cell a *pseudotime*: its position along that trajectory.
`start.clus` and `end.clus` set the direction, from the earliest cluster
to the latest. GeneSwitches expects pseudotime in a column named
`Pseudotime`, so we copy it there.

``` r
reference_sce  <- slingshot(reference_sce,
                            clusterLabels = "seurat_clusters",
                            start.clus  = "2",
                            end.clus = "1",
                            reducedDim = "UMAP")

# Copy pseudotime into the column name that GeneSwitches expects
colData(reference_sce)$Pseudotime <- reference_sce$slingPseudotime_1
```

### Plot the trajectory

``` r
# Create a colour palette with one colour per pseudotime bin
colors <- colorRampPalette(brewer.pal(11, "Spectral")[-6])(100)
plotcol <- colors[cut(reference_sce$slingPseudotime_1, breaks = 100)]
# Plot the UMAP coloured by pseudotime, with the fitted trajectory in black
plot(reducedDims(reference_sce)$UMAP, col = plotcol, pch = 16, asp = 1)
lines(SlingshotDataSet(reference_sce), lwd = 2, col = "black")
```

<img src="./man/figures/EPI-slingshot.png" alt="" width="100%" />

Cells are coloured by pseudotime, from red (early) to blue (late), and
the black line shows the fitted trajectory. It runs in the same
direction as the days of development in the previous plot.

## 5. Identify switching genes in the reference

### Binarize expression and fit switching points

GeneSwitche's `binarize_exp` turns each gene’s expression into a simple on/off state.
A gene counts as *on* in a cell when its expression is above
`binarize_cutoff`, here 1. GeneSwitches then fits a logistic model using
`find_switch_logistic_fastglm` to each gene to find the pseudotime at which 
it switches on or off.

``` r
# Binarize the reference expression data
reference_sce <- binarize_exp(reference_sce,
                              fix_cutoff = TRUE,
                              binarize_cutoff = 1,
                              ncores = 1)

# Find the pseudotime at which each gene switches
reference_sce <- find_switch_logistic_fastglm(reference_sce,
                                              downsample = TRUE,
                                              show_warning = FALSE)
```

> **Note:** `binarize_exp()` and `find_switch_logistic_fastglm()` are
> slow and can take tens of minutes to run.

### Visualise the switching genes

Extract every switching gene and plot where each one switches along the
trajectory:

``` r
switching_genes <- filter_switchgenes(reference_sce,
                                      allgenes = TRUE,
                                      r2cutoff = 0)

# Plot each gene's switching point on a pseudotime timeline
plot_timeline_ggplot(switching_genes,
                     timedata = colData(reference_sce)$Pseudotime,
                     txtsize = 3)
```

<img src="./man/figures/EPI-timeline-plot1.png" alt="" width="100%" />

How to read this plot:

- **x-axis:** the pseudotime at which each gene switches.
- **y-axis:** how well the switch fits the data (PseudoR²). Genes that switch
  on are plotted above the line and genes that switch off are plotted
  below it.

To check a switching gene, plot its expression on the reference UMAP
with Seurat’s `FeaturePlot()`. Here we plot the best-fitting switching
gene, the first in `switching_genes`:

``` r
FeaturePlot(reference_seu, features = switching_genes$geneID[1], reduction = "umap", min.cutoff = "q10", max.cutoff = "q90") + ggtitle(switching_genes$geneID[1])
```

<img src="./man/figures/EPI-featureplot_top_SG_seurat.png" alt="" width="100%" />

The top gene, KHDC1L, is expressed in the earlier part of the trajectory
and switches off towards the end (bottom left).

## 6. Choose the number of switching genes

The number of switching genes you use has a large effect on how accurate
PPR is:

- Too many: uninformative genes add noise.
- Too few: informative genes are left out.

`precision()` helps you find the best number. For each candidate number
of genes, it predicts the position of the reference cells and reports
the mean inaccuracy, which is the average distance between each cell’s
predicted and true positions. **Lower is better.**

Start with the default broad search, which tests 0 to 500 genes in steps
of 25:

``` r
precision(reference_sce)
```

<img src="./man/figures/EPI-precision1_plot.png" alt="" width="100%" />

Inaccuracy is lowest at around 100 genes and rises again as more genes
are added. Next, narrow the search to the range around that minimum, in
steps of 1:

``` r
precision(reference_sce, n_sg_range = seq(50, 150, 1))
```

<img src="./man/figures/EPI-precision2_plot.png" alt="" width="100%" />

The number of genes with the lowest inaccuracy is labelled on the plot.

### Keep the top switching genes

For this dataset, the optimum is **114** switching genes, so we keep the
114 best-fitting genes:

``` r
switching_genes <- filter_switchgenes(reference_sce,
                                      allgenes = TRUE,
                                      r2cutoff = 0,
                                      topnum = 114)
```

Plot the timeline again to check the filtered set:

``` r
# Plot the filtered switching genes on the timeline
plot_timeline_ggplot(switching_genes,
                     timedata = colData(reference_sce)$Pseudotime,
                     txtsize = 3)
```

<img src="./man/figures/EPI-timeline-plot2.png" alt="" width="100%" />

## 7. Measure accuracy on the reference

Before predicting the samples, check how well PPR works on this
trajectory. Here we predict the position of every reference cell and
compare it with the pseudotime that Slingshot assigned.

``` r
# Keep only the selected switching genes in the reference
reference_reduced_sce <- reduce_counts_matrix(reference_sce, switching_genes)
# Predict the position of each reference cell on the trajectory
reference_ppr <- predict_position(reference_reduced_sce, switching_genes)

# Compare predicted and true positions, and plot the result
accuracy_test(reference_ppr, reference_sce, plot = TRUE)
```

<img src="./man/figures/EPI-accuracy_plot.png" alt="" width="100%" />

The histogram shows, for each cell, how far the predicted position is
from its true position on the 0–100 trajectory scale. Most cells are
placed close to their true position, with a mean distance of about 9.

## 8. Predict the position of the samples

### Binarize the sample data

First, reduce each sample to the selected switching genes. Then binarize
its expression with the same cutoff as the reference.

``` r
# Keep only the selected switching genes in each sample
samples_sce <- lapply(samples_sce, reduce_counts_matrix, switching_genes)

# Binarize each sample's expression data
samples_binarized <- lapply(samples_sce,
                            binarize_exp,
                            fix_cutoff = TRUE,
                            binarize_cutoff = 1,
                            ncores = 1)
```

### Predict positions

`predict_position()` estimates the position of every cell in each
sample. For each sample, the result is stored as a `PPR_OBJECT`.

``` r
# Predict the position of each sample's cells on the reference trajectory
samples_ppr <- lapply(samples_binarized, predict_position, switching_genes)
```

### Detailed plot

PPR plots are built in layers:

- `ppr_plot()` draws an empty canvas.
- `reference_idents()` shows where each reference group (here, each day)
  lies along the trajectory.
- `sample_prediction()` adds a sample’s predicted position. Here,
  `Sample 1` is LW120 and `Sample 2` is LW122.
- `switching_times()` marks the points where selected genes switch.

The code below builds the plot layer by layer:

``` r
# Draw the canvas, the reference days, and the first sample (LW120)
ppr_plot() +
  reference_idents(reference_sce, "time") +
  sample_prediction(samples_ppr[[1]], label = "Sample 1", col = "red")

# Add the second sample (LW122)
sample_prediction(samples_ppr[[2]], label = "Sample 2", col = "blue")

# Mark where three selected genes switch
switching_times(c("TKTL1", "CYYR1", "KHDC1L"), switching_genes)
```

<img src="./man/figures/EPI-sample1.png" alt="" width="100%" />

How to read this plot:

- **Top panel:** the spread of pseudotime for each reference day.
- **Lines:** each sample’s PPR score at every position on the
  trajectory. A higher score means more of the sample’s switching genes
  agree with that position.
- **Dashed coloured lines:** each sample’s predicted position, where its
  score peaks. LW122 peaks at about 28 and LW120 at about 38, which
  lines up with days 6–7 of the reference.
- **Dashed black lines:** the switching points of the selected genes.

### Summary plot

For a quick overview, `ppr_vioplot()` draws one violin per sample and
one per reference day, all on the same trajectory axis:

``` r
ppr_vioplot(samples_ppr, reference_sce, ident = "time")
```

<img src="./man/figures/EPI-PPR-vioplot.png" alt="" width="100%" />

Both samples sit between the day 6 and day 7 reference cells, with LW122
placed slightly earlier than LW120.

## Summary

In this tutorial you:

1.  downloaded a reference of epiblast development and two query
    samples.
2.  inferred pseudotime for the reference with Slingshot.
3.  binarized the reference expression data and identified switching
    genes with GeneSwitches.
4.  chose the optimum number of switching genes with `precision()`.
5.  measured the accuracy of PPR on the reference with
    `accuracy_test()`.
6.  predicted the developmental position of each sample and visualised
    the results.

### Next steps

- To build a reference trajectory from your own data, see the
  [trajectory-building tutorial](trajectoryTutorial.Rmd) (work in
  progress).
- For details of each function, see its help page, for example
  `?predict_position`.
