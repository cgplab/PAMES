#' Check that a matrix contains beta-values
#'
#' PAMES works with beta-values in the range 0-1. Methylation percentages
#' (range 0-100) must be divided by 100 first.
#'
#' @param x A numeric matrix.
#' @keywords internal
assert_beta_scale <- function(x) {
    arg <- deparse(substitute(x))
    assertthat::assert_that(is.numeric(x), msg = sprintf("'%s' must be numeric", arg))
    rng <- suppressWarnings(range(x, na.rm = TRUE))
    if (all(is.finite(rng))) {
        assertthat::assert_that(rng[1] >= 0 && rng[2] <= 1,
            msg = sprintf("'%s' must contain beta-values in [0, 1] (found range %g-%g); divide percentages by 100",
                          arg, rng[1], rng[2]))
    }
    invisible(TRUE)
}
