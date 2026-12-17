#' Reduce beta values from CpG sites to genomic regions
#'
#' Reduce several beta values from different CpG sites to a single beta value
#' associated to one genomic region (such as CpG islands).
#' Different technologies retrieve DNA methylation levels of
#' different CpG sites. This function makes possible a direct comparison.
#'
#' @param beta_table A matrix of beta-values (range 0-1).
#' @param cpg_sites A data.frame reporting the genomic location of CpG sites
#' (chromosome, position). Coordinates must be whole numbers. Sites are matched by
#' name: column \code{Probe} must report the row names of \code{beta_table} (in any
#' order). Without it, rows must be in the same order. Sites without a genomic
#' location are ignored.
#' @param cpg_regions A data.frame reporting the genomic location of genomic regions
#' (chromosome, start, end); other columns are ignored. Coordinates must be
#' whole numbers. Regions are named
#' \code{chr:start-end}.
#' @param min_CpGs An integer (default=3). Minimum number of CpG sites
#' within a single genomic region (return NA otherwise).
#' @param method Function to summarise a region: either `mean` (default) or `median`.
#' @return A matrix of beta values, each row corresponding to one region.
#' @importFrom stats median
#' @export
#' @examples
#' reduced_data <- reduce_to_regions(bs_seq_toy_matrix, bs_seq_toy_sites, cpg_islands_hg19[1:10,])
reduce_to_regions <- function(beta_table, cpg_sites, cpg_regions, min_CpGs = 3, method=c("mean", "median")){

    message(sprintf("[%s] # Reduce to regions #", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
    # check parameters
    method <- match.arg(method)
    assertthat::assert_that(is.numeric(min_CpGs))
    assertthat::assert_that(min_CpGs > 0)
    assertthat::assert_that(ncol(cpg_sites) >= 2)
    assertthat::assert_that(ncol(cpg_regions) >= 3)
    assertthat::assert_that(length(intersect(cpg_regions[[1]], cpg_sites[[1]])) > 0,
                            msg="No shared chromosomes between cpg_sites and cpg_regions. Check chromosome names.")
    assert_coordinates(cpg_sites[[2]], "Coordinates of cpg_sites")
    assert_coordinates(cpg_regions[[2]], "Start coordinates of cpg_regions")
    assert_coordinates(cpg_regions[[3]], "End coordinates of cpg_regions")
    beta_table <- as.matrix(beta_table)
    assert_beta_scale(beta_table)

    cpg_sites <- align_sites(beta_table, cpg_sites, "cpg_sites")
    has_location <- has_genomic_location(cpg_sites[[1]], cpg_sites[[2]])
    cpg_sites <- cpg_sites[has_location,]
    beta_table <- beta_table[has_location,,drop=FALSE]

    # region names from coordinates, so that they are unique (different regions are never merged downstream)
    # (as integers, to avoid the scientific notation, e.g. "1:4e+07-40000100")
    region_names <- paste0(cpg_regions[[1]], ":", as.integer(cpg_regions[[2]]), "-", as.integer(cpg_regions[[3]]))

    message(sprintf("[%s] Finding overlaps...", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
    regions_range <- GenomicRanges::GRanges(seqnames = cpg_regions[[1]],
                                            ranges = IRanges::IRanges(start = cpg_regions[[2]],
                                                                      end = cpg_regions[[3]],
                                                                      names = region_names))
    sites_range <- GenomicRanges::GRanges(cpg_sites[[1]], ranges = IRanges::IRanges(start=cpg_sites[[2]], width=1))
    overlaps <- GenomicRanges::findOverlaps(regions_range, sites_range)
    if (length(overlaps) == 0){
        message(sprintf("[%s] No overlaps found", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
        return(NULL)
    }

    message(sprintf("[%s] Reducing beta values...", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
    reduced_table <- matrix(NA_real_, length(regions_range), ncol(beta_table),
                            dimnames = list(names(regions_range), colnames(beta_table)))
    # insert reduced beta values at appropriate positions (leave uncovered regions to NA)

    subject_hits <- S4Vectors::subjectHits(overlaps)
    query_hits <- S4Vectors::queryHits(overlaps)
    idx_list <- tapply(subject_hits, query_hits, function(idx) return(idx))
    # skip regions with not enough sites
    above_thr_regions <- which(sapply(idx_list, length) >= min_CpGs)

    if (length(above_thr_regions) == 0){
        message(sprintf("[%s] No region overlaps enough sites", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
        return(reduced_table)
    }

    idx_list <- idx_list[above_thr_regions]
    pb <- utils::txtProgressBar(max=length(idx_list), style=3, width=80)
    reduced_data <- lapply(seq_along(idx_list), function(i) {
            utils::setTxtProgressBar(pb, i)
            summarise_region(beta_table[idx_list[[i]],,drop = FALSE], min_CpGs, method)
    })
    close(pb)

    # names of idx_list are the indexes of the overlapping regions
    reduced_table[as.integer(names(idx_list)),] <- do.call(rbind, reduced_data)

    message(sprintf("[%s] Done", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
    return(reduced_table)
}

#' Reduce many CpG sites to one CpG region
#'
#' If the number of sites is sufficient, take the median/mean value else return NA.
#' @param x A subset matrix.
#' @param n Minimum required number of sites per region (return NA otherwise).
#' @param method Either `median` or `mean`.
#' @return A vector
#' @keywords internal
summarise_region <- function(x, n, method) {
    # remove fully NA sites
    valid_sites <- which(rowSums(is.na(x)) != ncol(x))
    x <- x[valid_sites,,drop=FALSE]
    if (nrow(x) < n) {
        return(rep(NA_real_, ncol(x)))
    } else if (method=="median"){
        return(apply(x, 2, median, na.rm = TRUE))
    } else if (method=="mean"){
        return(apply(x, 2, mean, na.rm = TRUE))
    }
}
