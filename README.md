# PathPinpointR

[![GitHub R package version](https://img.shields.io/github/r-package/v/UoSDDNB/PathPinpointR)](https://github.com/UoSDDNB/PathPinpointR)
[![License: GPL-3](https://img.shields.io/badge/License-GPL--3-blue.svg)](LICENSE.md)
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
