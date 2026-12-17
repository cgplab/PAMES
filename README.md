
# PAMES
Purity Assessment from DNA MEthylation Sites

<!-- badges: start -->
<!-- badges: end -->

## Citation
[Benelli, M., Romagnoli, D., & Demichelis, F. (2018). 
Tumor purity quantification by clonal DNA methylation signatures. 
Bioinformatics.](https://doi.org/10.1093/bioinformatics/bty011)

## Installation

You can install PAMES from [GitHub](https://github.com/) with:

``` r
# install.packages("remotes")
remotes::install_github("cgplab/PAMES")
```

## Usage

`run_PAMES` runs the entire pipeline. It requires two matrices of beta-values
(tumor and control samples, CpG sites by rows) and a table with the genomic
location of the CpG sites (chromosome, position). Sites are matched by name: the
table must have a column `Probe` with the row names of the matrices, in any
order:

``` r
library(PAMES)

# CpG sites (e.g. Illumina BeadChips)
results <- run_PAMES(tumor_table, control_table, illumina450k_hg38)

# genomic regions, if cpg_regions is provided (e.g. Bisulphite Sequencing)
results <- run_PAMES(tumor_table, control_table, cpg_sites,
                     cpg_regions = cpg_islands_hg38)

results$purity      # purity of each tumor sample
results$info_sites  # informative sites (or regions)
results$auc         # AUC scores
```

See the vignette for a step-by-step guide. To read it, install PAMES with
`remotes::install_github("cgplab/PAMES", build_vignettes = TRUE)`, then run:

``` r
vignette("PAMES")
```
