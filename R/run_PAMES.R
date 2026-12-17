#' Run the entire PAMES pipeline
#'
#' Estimate the purity (or the tumor content) of a set of tumor samples with a
#' single call, from beta-values to purity scores.
#'
#' By default the pipeline works on CpG sites (e.g. Illumina BeadChips) and runs
#' \code{\link{get_AUC}}, \code{\link{find_informative_sites}} and
#' \code{\link{get_purity}}.
#'
#' If \code{cpg_regions} is provided, the pipeline works on genomic regions
#' (e.g. Bisulphite Sequencing): tumor and control tables are first reduced with
#' \code{\link{reduce_to_regions}}, then the pipeline runs
#' \code{\link{get_AUC}}, \code{\link{find_informative_regions}} and
#' \code{\link{get_purity}}.
#'
#' If no informative site (or region) is found, purity is \code{NA} and a
#' warning is raised.
#'
#' @inheritParams find_informative_sites
#' @inheritParams get_AUC
#' @param tumor_table A matrix of beta-values (range 0-1) of tumor samples.
#' @param control_table A matrix of beta-values (range 0-1) of control/normal
#' samples, with the same rows as \code{tumor_table}.
#' @param ref_table A data.frame with first two columns reporting the genomic
#' location of CpG sites (chromosome, position). Sites are matched by name: column
#' \code{Probe} must report the row names of \code{tumor_table} (in any order).
#' Without it, rows must be in the same order.
#' @param cpg_regions A data.frame reporting the genomic location of genomic
#' regions (chromosome, start, end), such as \code{\link{cpg_islands_hg19}}.
#' If provided, purity is estimated from regions instead of single sites
#' (default=NULL).
#' @param min_CpGs Minimum number of CpG sites within a single genomic region
#' (default=3). Used only with \code{cpg_regions}.
#' @param reduce_method Function to summarise a region: either "mean" (default)
#' or "median". Used only with \code{cpg_regions}.
#' @param max_sites Maximum number of sites (or regions, with \code{cpg_regions})
#' to retrieve (default=20).
#' @param min_distance Exclude sites located at less than \code{min_distance}
#' from a higher-ranking selected site (default = 1e6 bps). Ignored with
#' \code{cpg_regions}.
#' @return A list with elements:
#' \describe{
#'   \item{purity}{data.frame of purity scores, see \code{\link{get_purity}}}
#'   \item{info_sites}{data.frame of the informative sites (or regions) used, see
#'     \code{\link{find_informative_sites}} and \code{\link{find_informative_regions}}}
#'   \item{auc}{data.frame of AUC scores, see \code{\link{get_AUC}}}
#' }
#' @export
#' @examples
#' ## Illumina BeadChip data: CpG sites
#' results <- run_PAMES(tumor_toy_data, control_toy_data, illumina27k_hg19)
#' results$purity
#'
#' ## Illumina BeadChip data: CpG islands
#' results <- run_PAMES(tumor_toy_data, control_toy_data, illumina27k_hg19,
#'                      cpg_regions = cpg_islands_hg19)
#' results$purity
#'
#' ## Bisulphite Sequencing data: CpG islands
#' results <- run_PAMES(bs_seq_toy_matrix[,1:10], bs_seq_toy_matrix[,11:20], bs_seq_toy_sites,
#'                      cpg_regions = cpg_islands_hg19[1:1000,])
#' results$purity
run_PAMES <- function(tumor_table, control_table, ref_table,
                      cpg_regions = NULL,
                      max_NA_data = 0, min_CpGs = 3, reduce_method = c("mean", "median"),
                      max_sites = 20, min_distance = 1e6, percentiles = c(0, 100),
                      hyper_range = c(min = .40, max = .90), hypo_range = c(min = .10, max = .60),
                      control_costraints = c(.30, .70),
                      method = c("even", "top", "hyper", "hypo"), cores = 1){

    # check parameters (the others are checked by the single functions)
    method <- match.arg(method)
    reduce_method <- match.arg(reduce_method)
    assertthat::assert_that(is.matrix(tumor_table))
    assertthat::assert_that(is.matrix(control_table))
    assertthat::assert_that(is.data.frame(ref_table))
    assertthat::assert_that(nrow(tumor_table) == nrow(control_table),
                            msg = "tumor_table and control_table must have the same number of rows")
    assertthat::assert_that(identical(rownames(tumor_table), rownames(control_table)),
                            msg = "tumor_table and control_table must have the same row names")
    assertthat::assert_that(ncol(ref_table) >= 2)
    assert_coordinates(ref_table[[2]], "Coordinates of ref_table")
    ref_table <- align_sites(tumor_table, ref_table)
    assertthat::assert_that(is.numeric(max_NA_data))
    assertthat::assert_that(is.numeric(max_sites))
    # fail before the (slow) calculation of AUC
    if (method == "even")
        assertthat::assert_that(max_sites %% 2 == 0, msg = "method is set to 'even' but 'max_sites' is not even")

    use_regions <- !is.null(cpg_regions)
    if (use_regions) {
        assertthat::assert_that(is.data.frame(cpg_regions),
                                msg = "cpg_regions must be a data.frame (chromosome, start, end)")
        tumor_table <- reduce_to_regions(tumor_table, ref_table, cpg_regions,
                                         min_CpGs = min_CpGs, method = reduce_method)
        control_table <- reduce_to_regions(control_table, ref_table, cpg_regions,
                                           min_CpGs = min_CpGs, method = reduce_method)
        if (is.null(tumor_table) || is.null(control_table))
            stop("No CpG site overlaps 'cpg_regions'")
    }

    usable <- rowMeans(is.na(tumor_table)) <= max_NA_data & rowMeans(is.na(control_table)) <= max_NA_data
    if (!any(usable))
        stop(sprintf("No usable %s: too many missing beta-values (see 'max_NA_data'%s)",
                     if (use_regions) "regions" else "sites",
                     if (use_regions) " and 'min_CpGs'" else ""))

    auc <- get_AUC(tumor_table, control_table, max_NA_data = max_NA_data, cores = cores)

    if (!use_regions) {
        info_sites <- find_informative_sites(tumor_table, control_table, auc, ref_table, cores = cores,
                                             max_sites = max_sites, min_distance = min_distance,
                                             percentiles = percentiles,
                                             hyper_range = hyper_range, hypo_range = hypo_range,
                                             control_costraints = control_costraints, method = method)
    } else {
        info_sites <- find_informative_regions(tumor_table, control_table, auc, cores = cores,
                                               max_regions = max_sites, percentiles = percentiles,
                                               hyper_range = hyper_range, hypo_range = hypo_range,
                                               control_costraints = control_costraints, method = method)
    }

    purity <- get_purity(tumor_table, info_sites)

    return(list(purity = purity, info_sites = info_sites, auc = auc))
}
