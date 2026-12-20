
<!-- synthetic-tutorial.md is generated from synthetic-tutorial.Rmd. Please edit that file -->

# PathPinpointR tutorial: synthetic data

PathPinpointR (PPR) estimates where a sample sits along a reference
trajectory, such as a developmental time course. It does this using
*switching genes*, which are genes that turn on or off at a defined
point along the trajectory.

This tutorial runs the complete PPR workflow on a small synthetic
dataset. Because the data are simulated, the true position of every cell
is known, so you can see how accurately PPR recovers it. This makes it a
good starting point before you apply PPR to your own data.

### What you will do

1.  Install and load the required packages.
2.  Generate a synthetic reference trajectory and two samples taken from
    it.
3.  Order the reference cells along the trajectory (pseudotime) with
    [Slingshot](https://bioconductor.org/packages/slingshot/).
4.  Identify switching genes in the reference with
    [GeneSwitches](https://github.com/SGDDNB/GeneSwitches).
5.  Choose how many switching genes to use.
6.  Measure how accurately PPR predicts positions on the reference.
7.  Predict and visualise the position of each sample on the trajectory.

### Assumptions

PPR assumes that:

- each sample lies on the chosen reference trajectory.
- each sample comes from a distinct part of the trajectory. A sample
  whose cells are spread evenly across the whole trajectory will be
  placed near its centre.

### Before you start

The code below is written for R. Two steps, binarization and
switching-gene fitting, can take tens of minutes to run on a laptop.

## 1. Set up

### Install the required packages

Run the following code once to install every package needed for PPR and
for this tutorial. It installs any missing CRAN and Bioconductor
packages, then installs GeneSwitches from GitHub.

``` r
required_packages <- c("SingleCellExperiment", "Biobase", "fastglm", "ggplot2",
                       "monocle", "plyr", "RColorBrewer", "ggrepel", "ggridges",
                       "gridExtra", "devtools", "remotes", "mixtools", "Seurat",
                       "parallel", "RColorBrewer", "mclust", "slingshot",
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

> **Windows users:**
> [Rtools](https://cran.r-project.org/bin/windows/Rtools) is required to
> install PathPinpointR and GeneSwitches from source.

### Install PathPinpointR

Install the latest version of PathPinpointR from GitHub:

``` r
devtools::install_github("UoSDDNB/PathPinpointR")
```

### Load the packages

``` r
library(PathPinpointR)
library(Seurat)
library(ggplot2)
library(SingleCellExperiment)
library(slingshot)
library(RColorBrewer)
library(GeneSwitches)
library(mclust)
```

## 2. Generate the synthetic data

`get_synthetic_data()` simulates a reference trajectory of 300 cells and
returns it as a `SingleCellExperiment` object. The simulation follows
the approach used in the [Slingshot
vignette](https://bioconductor.org/packages/devel/bioc/vignettes/slingshot/inst/doc/vignette.html).

Each simulated gene follows one of four patterns along the trajectory:

- **Constant:** no change in expression.
- **Activation:** expression rises at a set point.
- **Deactivation:** expression falls at a set point.
- **Transient:** expression rises and then falls.

Gradual switches are modelled with smooth functions (`atan`). The
function also normalises the counts, computes a PCA, and groups the
cells into six clusters.

To stand in for real samples, we take two groups of cells from the
reference:

| Sample  | Cells     | Region of the trajectory |
|---------|-----------|--------------------------|
| `Early` | c20–c45   | early                    |
| `Late`  | c220–c240 | late                     |

``` r
### Genertate the reference data (can take a few minutes)
reference_sce <- get_synthetic_data()
# Generate the sample data by subsetting the reference data
# in one sample inlcude c20-c45, in the other c220-c240.
samples_sce <- list(reference_sce[,c(20:45)], reference_sce[,c(220:240)]) 
# name the samples
names(samples_sce) <- c("Early", "Late")
```

## 3. Build the reference trajectory

### View the reference data

Plot the first two principal components of the reference, colouring each
cell by its cluster.

``` r
# Plot the reference data, colored by cluster.
plot(reducedDims(reference_sce)$PCA,
                 col = brewer.pal(9,"Set1")[colData(reference_sce)$GMM],
                 pch=16, asp = 1)
# add a legend
legend("topright",
       legend = levels(colData(reference_sce)$clust_names),
       fill = brewer.pal(9,"Set1"))
```

<img src="./man/figures/SLING-reference-PCA-plot.png" alt="" width="100%" />

The cells form a single continuous path that runs through the clusters
in order.

### Infer pseudotime with Slingshot

Slingshot fits a trajectory through the clusters and gives each cell a
*pseudotime*: its position along that trajectory. GeneSwitches expects
this value in a column named `Pseudotime`, so we copy it there.

``` r
# Slingshot
reference_sce <- slingshot(reference_sce,
                 clusterLabels = 'GMM',
                 reducedDim = 'PCA')

#Rename the Pseudotime column to work with GeneSwitches
colData(reference_sce)$Pseudotime <- reference_sce$slingPseudotime_1
```

### Plot the trajectory

``` r
# Generate colors
colors <- colorRampPalette(brewer.pal(11, "Spectral")[-6])(100)
plotcol <- colors[cut(reference_sce$slingPseudotime_1, breaks = 100)]
# Plot the data
plot(reducedDims(reference_sce)$PCA, col = plotcol, pch=16, asp = 1)
lines(SlingshotDataSet(reference_sce), lwd = 2, col = "black")
```

<img src="./man/figures/SLING-slingshot.png" alt="" width="100%" />

Cells are coloured by pseudotime, and the black line shows the fitted
trajectory.

## 4. Identify switching genes in the reference

### Binarize expression and fit switching points

GeneSwitches turns each gene’s expression into a simple on/off state. A
gene counts as *on* in a cell when its expression is above
`binarize_cutoff`. GeneSwitches then fits a logistic model to each gene
to find the pseudotime at which it switches.

``` r
# binarize the expression data of the reference
reference_sce <- binarize_exp(reference_sce,
                              fix_cutoff = TRUE,
                              binarize_cutoff = 0.4,
                              ncores = 1)

# Find the switching point of each gene in the reference data
reference_sce <- find_switch_logistic_fastglm(reference_sce,
                                              downsample = TRUE,
                                              show_warning = FALSE)
```

> **Note:** `binarize_exp()` and `find_switch_logistic_fastglm()` are
> slow and can take tens of minutes to run.

### Visualise the switching genes

Extract every switching gene and plot where each one switches along the
trajectory.

``` r
switching_genes <- filter_switchgenes(reference_sce,
                                      allgenes = TRUE,
                                      r2cutoff = 0)

# Plot the timeline using plot_timeline_ggplot
plot_timeline_ggplot(switching_genes,
                     timedata = colData(reference_sce)$Pseudotime,
                     txtsize = 3)
```

<img src="./man/figures/SLING-timeline-plot1.png" alt="" width="100%" />

How to read this plot:

- **x-axis:** the pseudotime at which each gene switches.
- **y-axis:** how well the switch fits the data (R²). Genes that switch
  on are plotted above the line and genes that switch off are plotted
  below it.

Because of the way the synthetic data were built, the switching genes
are not spread evenly along the trajectory.

## 5. Choose the number of switching genes

The number of switching genes you use has a large effect on how accurate
PPR is:

- Too many: uninformative genes add noise.
- Too few: informative genes are left out.

`precision()` helps you find the best number. For each candidate number
of genes, it predicts the position of the reference cells and reports
the mean inaccuracy, which is the average distance between each cell’s
predicted and true positions. **Lower is better.**

Start with a broad search:

``` r
precision(reference_sce, n_sg_range = seq(0, 800, 25))
```

<img src="./man/figures/SLING-precision1_plot.png" alt="" width="100%" />

Inaccuracy keeps falling as more genes are added. Next, narrow the
search to the region around the lowest point:

``` r
precision(reference_sce, n_sg_range = seq(722, 822,2))
```

<img src="./man/figures/SLING-precision2_plot.png" alt="" width="100%" />

The number of genes with the lowest inaccuracy is labelled on the plot.

### Keep the top switching genes

For this dataset, the optimum is **772** switching genes, so we keep the
772 best-fitting genes. With real biological data, the optimum is
usually lower, because real data contain more uninformative genes.

``` r
switching_genes <- filter_switchgenes(reference_sce,
                                      allgenes = TRUE,
                                      r2cutoff = 0,
                                      topnum = 772)
```

Plot the timeline again to check the filtered set:

``` r
# Plot the timeline using plot_timeline_ggplot
plot_timeline_ggplot(switching_genes,
                     timedata = colData(reference_sce)$Pseudotime,
                     txtsize = 3)
```

<img src="./man/figures/SLING-timeline-plot2.png" alt="" width="100%" />

The least informative genes have been removed.

## 6. Measure accuracy on the reference

Before predicting the samples, check how well PPR works on this
trajectory. Here we predict the position of every reference cell and
compare it with the pseudotime that Slingshot assigned.

``` r
# predict the position of cells in the reference trajectory.
reference_ppr <- predict_position(reference_sce, switching_genes)

# plot the accuracy of the prediction
accuracy_test(reference_ppr, reference_sce, plot = TRUE)
```

<img src="./man/figures/SLING-accuracy_plot.png" alt="" width="100%" />

The histogram shows, for each cell, how far the predicted position is
from its true position on the 0–100 trajectory scale. Most cells are
placed within a few units of their true position.

## 7. Predict the position of the samples

### Binarize the sample data

First, reduce each sample to the selected switching genes. Then binarize
its expression in the same way as the reference.

``` r
# First reduce the sample data to only include the switching genes.
samples_sce <- lapply(samples_sce, reduce_counts_matrix, switching_genes)

# binarize the expression data of the samples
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
# Iterate through each Seurat object in the predicting their positons,
# on the reference trajectory, using PathPinpointR.
samples_ppr <- lapply(samples_binarized, predict_position, switching_genes)
```

## 8. Visualise the results

### Detailed plot

PPR plots are built in layers:

- `ppr_plot()` draws an empty canvas.
- `sample_prediction()` adds a sample’s predicted position. Here,
  `Sample 1` is the `Early` sample and `Sample 2` is the `Late` sample.
- `reference_idents()` shows where each reference cluster lies along the
  trajectory.
- `switching_times()` marks the points where selected genes switch.

The code below builds the plot layer by layer:

``` r
ppr_plot() +
  # show the predicted position of the first sample
  sample_prediction(samples_ppr[[1]], label = "Sample 1", col = "red") +
  # inlcude the position of cells in the reference data, by they cluster labels.
  reference_idents(reference_sce, "clust_names")

# show the predicted position of the second sample
sample_prediction(samples_ppr[[2]], label = "Sample 2", col = "blue")

# show the points at which selected genes switch.
switching_times(c("G1172", "G1346", "G901"), switching_genes)
```

<img src="./man/figures/Sling-PPR.png" alt="" width="100%" />

### Summary plot

For a quick overview, `ppr_vioplot()` draws one violin per sample and
one per reference cluster, all on the same trajectory axis.

``` r
ppr_vioplot(samples_ppr, reference_sce, ident = "clust_names")
```

<img src="./man/figures/Sling-PPR-vioplot.png" alt="" width="100%" />

As expected, the `Early` sample is placed early on the trajectory and
the `Late` sample is placed late, alongside the reference clusters they
were taken from.

## Summary

In this tutorial you:

1.  generated a synthetic developmental trajectory and took two samples
    from it.
2.  inferred pseudotime for the reference with Slingshot.
3.  binarized the reference expression data and identified switching
    genes with GeneSwitches.
4.  chose the optimum number of switching genes with `precision()`.
5.  measured the accuracy of PPR on the reference with
    `accuracy_test()`.
6.  predicted the position of each sample on the trajectory and
    visualised the results.

### Next steps

- To apply PPR to real data, see the [epiblast
  tutorial](epiblast-tutorial.md).
- To build a reference trajectory from your own data, see the
  [trajectory-building tutorial](trajectoryTutorial.Rmd).
