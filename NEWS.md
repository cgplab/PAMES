# PAMES v4.1.1
- new vignette (`vignette("PAMES")`): a step-by-step guide to estimate purity
  from CpG sites and genomic regions, with the toy data
- README: install with `remotes`
# PAMES v4.1.0
- new function `run_PAMES`: run the entire pipeline with a single call, on
  genomic regions if `cpg_regions` is provided, on CpG sites otherwise. It
  returns a list with purity scores, informative sites (or regions) and AUC
  scores
- genomic coordinates with decimals are now rejected by `reduce_to_regions`,
  `find_informative_sites` and `run_PAMES`
- `reduce_to_regions`, `find_informative_sites` and `run_PAMES` match CpG sites by
  name (row names of beta-values and column `Probe` of the table of genomic
  locations) instead of only checking the number of rows: tables can be in a
  different order, and sites without a location are ignored. Without names, rows
  are assumed to be in the same order, with a warning
- `find_informative_sites` and `find_informative_regions` check that `auc` and
  beta-values report the same sites
- `bs_seq_toy_sites` has a new column `Probe`
- **bug fix**: `reduce_to_regions` never uses the scientific notation in region
  names (e.g. `1:4e+07-40000100`) when coordinates are stored as double
- new `tumor_toy_data` and `control_toy_data`: simulated beta-values of 5,000
  probes (20 tumor samples with known purity, 10 controls). Row names are now
  Illumina probe ids, matching `illumina27k_hg19`, `illumina27k_hg38` and the
  CpG islands
- `bs_seq_toy_matrix` now includes informative regions and tumor samples with
  known purity
# PAMES v4.0.1
- move from xz to bzip2 for faster download
- untrack manifest files
# PAMES v4.0.0
- **bug fix**: the 4th column of `cpg_islands` (`id`, e.g. `CpG:_116`) is not
  an island identifier but the number of CpG sites in the island;
  `reduce_to_regions` used it as region name, so different islands with the same
  number of sites got the same name and were merged downstream (e.g. by
  `find_informative_regions`/`get_purity`). The column is now an integer
  `n_sites`, and `reduce_to_regions` now always names regions by their
  coordinates, `chr:start-end` (the 4th column of `cpg_regions`, if any, is
  ignored);
- `cpg_islands` has been renamed `cpg_islands_hg19`; `cpg_islands` is kept as an
  alias of `cpg_islands_hg19` for backward compatibility;
- new dataset `cpg_islands_hg38`: UCSC CpG islands for hg38 (chromosomes
  chr1-chr22, chrX, chrY)
- `illumina27k_hg19`, `illumina27k_hg38`, `illumina450k_hg19`,
  `illumina450k_hg38`: genomic coordinates now come from the Zhou lab
  InfiniumAnnotation manifests; probes previously without location now have one
  (1,600 in `illumina27k_hg19`, 544 in `illumina27k_hg38`, 5,069 in
  `illumina450k_hg38`), 101 multi-mapping probes have a different location (66 in
  `illumina450k_hg19`, 35 in `illumina450k_hg38`), all other coordinates are
  unchanged;
- **breaking**: the annotation columns of the four Illumina tables have been
  replaced by annotations built with `annotatr`; all four tables now have the
  same columns `Chromosome`, `Genomic_Coordinate`, `Probe`, `Gene_Symbol`,
  `CpG_Feature`. `Gene_Symbol` lists, deduplicated, all genes whose basic gene
  features (promoters, 1-5 kb upstream, UTRs, exons, introns) overlap the probe
  (UCSC knownGene for both hg19 and hg38, instead of Illumina/GENCODE v22);
  `CpG_Feature` is the CpG island context. The hg38 columns `Gene_Type`,
  `Transcript_ID`, `Position_to_TSS`, `CGI_Coordinate` and `Feature_Type` have
  been removed;

# PAMES v3.1.0
Bug fixes:
- `get_AUC`: `max_NA_data` filter was inverted (kept sites with *more* missing values than allowed);
- `find_informative_sites`/`find_informative_regions`: hypo-methylated sites were ranked least-informative first and never selected by `method="top"`;
- `find_informative_regions`: the default `method="even"` always returned zero regions;
- `reduce_to_regions`: values were assigned to the wrong regions whenever a region had fewer than `min_CpGs` sites, and beta-values were rounded to 0/1;
- `find_informative_sites`: a candidate site without genomic location (e.g. the 1,600 unmapped probes of `illumina27k_hg19`) caused all lower-ranking sites to be discarded; sites without location (`NA`, `"*"`, negative coordinate) are now excluded from the selection;
- `find_informative_sites`: `min_distance` is now checked only against sites already kept (previously a discarded site could still exclude lower-ranking sites, e.g. sites spaced 600 kb apart were reduced to just the first one);
- `find_informative_sites`: `min_distance` is now applied also with methods `"top"`, `"hyper"` and `"hypo"` (previously only with `"even"`);
- `find_informative_sites`: with methods `"even"` and `"top"`, `min_distance` is checked between hyper- and hypo-methylated sites too (previously the two types were spaced independently);
- `get_purity`: now works with a single sample and with the output of `find_informative_regions` (`Region_type` column).

Other changes:
- all functions now require beta-values in the range 0-1 and fail on percentages; `bs_seq_toy_matrix` is now stored as beta-values;
- `reduce_to_regions` checks that `beta_table` and `cpg_sites` have the same number of rows; default `method` is now `"mean"`;
- parallel clusters are always stopped, also on error;
- GenomicRanges, IRanges and S4Vectors are back in `Imports`.

# PAMES v3.0.0
PAMES has been completely rewritten to work with our new framework [MiMeSis](https://github.com/cgplab/MIMESIS)
Major changes:
- all functions now return a data.frame instead of a vector: according to our experience, data.frames integrate better with pipelines;
- `get_AUC` replaces `compute_AUC` and takes as input a matrix of beta-values as originally produced by Illumina Beadchips (instead of rounded percentages);
- `find_informative_sites` and `find_informative_regions` replace `select_informative_sites` and `select_informative_regions`, respectively, and integrate the new `control_constraints` parameter;
- `get_purity` replace `compute_purity` and takes as input a data.frame (generated by `find_informative_sites`/`find_informative_regions`).

# PAMES v2.7.2
- rename `median_of_regions`: `reduce_region`
- add `method` parameter to `reduce_to_regions`: allow choice between "median" (default) or mean
# PAMES v2.7.1
- fix `select_informative_regions_ext` with flag `return_info=TRUE`
# PAMES v2.7.0
- renamed parameter `platform` to `ref_table`
# PAMES v2.5.0
- added new function (select_informative_sites_ext.R) that:
  - considers also control data distribution
  - use custom platform data (useful to filter out chromosomes X and Y)
  - return named vectors (names are either derived from rownames of tumor_data 
  or created with format "CpG_xxxxxxx")
- compute_purity now requires platform data (not just "450k" or "27k")
  addressing issue[#7](https://github.com/cgplab/PAMES/issues/7))

# PAMES v2.4.0
* deprecated parameter na_threshold in favor of min_sample_frac `compute_AUC` 
* added simplify parameter: if false return a data.frame reporting fraction of NA samples per site

# PAMES v2.3.5
* `compute_AUC` now returns a vector with the names of the CpG probes.

# PAMES v2.3.4
* Add `platform` parameter to `compute_purity` to address issue [#7](https://github.com/cgplab/PAMES/issues/7))

# PAMES v2.3.3
* Fix bug in `reduce_to_regions` (see issue [#6](https://github.com/cgplab/PAMES/issues/6))

# PAMES v2.3.1
* Fix bug in `compute_AUC`

# PAMES v2.3.0
* Add `percentiles` parameter for a more flexible selection of sites

# PAMES v2.2.0
* Even faster cluster reduction
* Fix bug: "top" method retrieved same sites of "hyper"

# PAMES v2.1.0
* Faster and simpler cluster reduction in `select_informative_sites`
* Removed internal functions:
    - `is_too_close`
    - `cluster_reduction`
* Added variable `method` to `select_informative_sites` and `select_informative_regions`
to select **even**, **top**, **hyper** or **hypo** methylated sites.

# PAMES v2.0.0
* PAMES have been rewritten to make the code simpler and the analysis run faster. 
Thanks to [GMFranceschini](https://github.com/GMFranceschini) for suggesting to
use `GenomicRanges`.

* Removed function:
    - `compute_islands_indexes.R`
* Renamed functions:
    - `reduce_to_islands.R` -> `reduce_to_regions.R`
* Renamed data:
    - `cpg_islands_df` -> `cpg_islands`
* Removed data:
    - `bs_toy_indexes`

# PAMES v1.1.0

* BUG correction: setting na_threshold to be greater than 1 didn't generate an error
(and resulted as having na_threshold set to 0.99)

# PAMES v1.0.1

* Faster compute_AUC thanks to Wilcoxon method

# PAMES v1.0.0

## New Features

* Added parallel computation to `compute_AUC` with argument `ncores`.

## Updated dataset

* `cpg_islands` has been renamed as `cpg_islands_df`
* `bs_tumor_toy_data` and `bs_control_toy_data` has been merged into `bs_toy_matrix`

## Changed behaviour

* All beta tables are now required to be percentage values.
