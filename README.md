# microeco <a href="https://chiliubio.github.io/microeco_tutorial/"><img src="./inst/logo.png" width=150 align="right" ></a>

An R package for downstream analysis of microbiome omics data

[![CRAN](https://www.r-pkg.org/badges/version/microeco)](https://cran.r-project.org/web/packages/microeco/index.html)
[![CRAN](https://cranlogs.r-pkg.org/badges/grand-total/microeco)](https://cran.r-project.org/web/packages/microeco/index.html)
<a href="https://mecotoolkit.com"><img src="https://img.shields.io/badge/APP-MecoToolkit-blue?style=flat-square" alt="APP: MecoToolkit"></a>
<a href="https://mecotoolkit.com"><img src="https://img.shields.io/badge/website-mecotoolkit.com-0b8f6a?style=flat-square" alt="Website"></a>

## Main Features
  + R6 Class to store and analyze data
  + Data preprocessing and normalization
  + Abundance/Composition visualization
  + Phylogenetic tree visualization
  + Niche analysis
  + Alpha diversity
  + Beta diversity
  + Differential abundance test
  + Machine learning
  + Null model analysis
  + Network analysis
  + Environmental data analysis
  + Functional prediction
  + Microbial source tracking analysis
  + Metabolites analysis
  + Multi-omics data integration analysis

## Install microeco in R

Install microeco package from CRAN. If you do not already have R/RStudio installed, please first install [R](https://www.r-project.org/) and [RStudio](https://posit.co/downloads/).
Open RStudio -> Tools -> Global Options -> Packages, select the appropriate mirror in Primary CRAN repository.

```r
install.packages("microeco")
```

Or install the latest development version from Github.

```r
# If devtools package is not installed, first install it
install.packages("devtools")
devtools::install_github("ChiLiubio/microeco")
```

## MecoToolkit: Interactive analysis app based on the microeco package

The [MecoToolkit](https://mecotoolkit.com/) app has been released for interactive microbiome data analysis on the local computer (https://mecotoolkit.com/). 
Install the app to access all its features, along with other microbiome analysis methods not covered in microeco package. 
No package/resource configuration is required. 
For more details on the project architecture, skills, and other information, please refer to the repository README (https://github.com/ChiLiubio/MecoToolkit).


## Tutorial
A detailed online **tutorial** (https://chiliubio.github.io/microeco_tutorial/) is provided with the package.
For offline use, the tutorial can also be downloaded and opened locally (https://github.com/ChiLiubio/microeco_tutorial/releases).
To view these links in an R session, run `?microeco`.
Please use a class name to search for its help document (e.g., `?microtable`) rather than searching for individual functions therein.
Before creating a new issue in the [Issues](https://github.com/ChiLiubio/microeco/issues), 
please read the guideline (https://chiliubio.github.io/microeco_tutorial/notes.html#github-issues).
To create a basic microtable object directly from outputs of other tools/platforms (e.g. QIIME2, HUMAnN, Kraken2 and phyloseq), 
please use the `file2meco` package (https://github.com/ChiLiubio/file2meco).
To help users familiarize themselves with the package using multi-omics data,
we also provide a systematic protocol (https://github.com/ChiLiubio/microeco_protocol_v1).


## Citation
Chi Liu, Xiangzhen Li, Felipe R. P. Mansoldo, Tong Chen, Fanzheng Meng, Ruixiang Tang, Siyu Zhou, Qinghua Yang, Ruixin Shao & Minjie Yao. 
microeco 2: A comprehensive R package for downstream analysis of microbiome omics data. 
**iMeta**, 2026, 5: e70132. https://doi.org/10.1002/imt2.70132

Chi Liu, Felipe R. P. Mansoldo, Hankang Li, Alane Beatriz Vermelho, Raymond Jianxiong Zeng, Xiangzhen Li & Minjie Yao. 
A workflow for statistical analysis and visualization of microbiome omics data using the R microeco package. 
**Nature Protocols**, 2026, 21: 1300–1324. https://doi.org/10.1038/s41596-025-01239-4

Chi Liu, Yaoming Cui, Xiangzhen Li & Minjie Yao. _microeco_: an R package for data mining in microbial community ecology.
**FEMS Microbiology Ecology**, 2021, 97(2): fiaa255. https://doi.org/10.1093/femsec/fiaa255



## Contributing

We welcome any contribution, including but not limited to code, idea and [tutorial](https://chiliubio.github.io/microeco_tutorial/).
Please report errors and questions on Github [Issues](https://github.com/ChiLiubio/microeco/issues).
Any contribution via [Pull requests](https://github.com/ChiLiubio/microeco/pulls) will be appreciated.
By participating in this project you agree to abide by the terms outlined in the [Contributor Code of Conduct](CODE_OF_CONDUCT.md).
