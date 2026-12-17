test_that("summarise_region works", {
    x <- rbind(rep(NA, 10), seq(.1, 1, .1), seq(.1, 1, .1) / 2)
    x[, 3] <- NA
    expect_equal(summarise_region(x, 2, "mean"), c(.075, .15, NaN, .3, .375, .45, .525, .6, .675, .75))
    expect_true(all(is.na(summarise_region(x, 3, "mean"))))
})

test_that("reduce_to_regions keeps beta-values and assigns them to the right region", {
    rg <- data.frame(chr = "1", start = c(1, 40, 100), end = c(10, 60, 110), id = c("A", "B", "C"))
    # B has too few sites
    beta <- matrix(c(.1, .2, .3, .5, .7, .8, .9), 7, 1, dimnames = list(letters[1:7], "s"))
    st <- data.frame(chr = "1", pos = c(5, 6, 7, 50, 105, 106, 107), Probe = letters[1:7])
    red <- suppressMessages(reduce_to_regions(beta, st, rg, min_CpGs = 2))
    expect_equal(red[, "s"], c(`1:1-10` = .2, `1:40-60` = NA, `1:100-110` = .8))
    # A has too few sites
    st2 <- data.frame(chr = "1", pos = c(5, 45, 46, 47, 105, 106, 107), Probe = letters[1:7])
    beta2 <- matrix(c(.1, .2, .3, .7, .7, .8, .9), 7, 1, dimnames = list(letters[1:7], "s"))
    red2 <- suppressMessages(reduce_to_regions(beta2, st2, rg, min_CpGs = 2))
    expect_equal(red2[, "s"], c(`1:1-10` = NA, `1:40-60` = .4, `1:100-110` = .8))
    red3 <- suppressMessages(reduce_to_regions(beta2, st2, rg, min_CpGs = 2, method = "median"))
    expect_equal(red3[, "s"], c(`1:1-10` = NA, `1:40-60` = .3, `1:100-110` = .8))
})

test_that("reduce_to_regions checks its input", {
    rg <- data.frame(chr = "1", start = 1, end = 10)
    expect_error(suppressMessages(reduce_to_regions(matrix(c(10, 20, 30)), data.frame(chr = "1", pos = 1:3), rg)),
                 "beta-values")
    expect_error(suppressMessages(reduce_to_regions(matrix(c(.1, .2)), data.frame(chr = "1", pos = 1:3), rg)),
                 "same number of rows")
    expect_error(suppressMessages(reduce_to_regions(tumor_toy_data, illumina27k_hg38, cpg_islands_hg19)), "No shared chromosomes")
})

test_that("reduce_to_regions works on toy data", {
    reduced_data <- suppressMessages(reduce_to_regions(bs_seq_toy_matrix, bs_seq_toy_sites, cpg_islands_hg19))
    expect_true(is.matrix(reduced_data))
    expect_equal(nrow(reduced_data), nrow(cpg_islands_hg19))
    expect_true(all(reduced_data >= 0 & reduced_data <= 1, na.rm = TRUE))
})

test_that("reduce_to_regions names regions by coordinates, ignoring the 4th column", {
    rg <- data.frame(chr = "1", start = c(1, 100), end = c(10, 110), n_sites = 3L)
    beta <- matrix(c(.1, .2, .3, .7, .8, .9), 6, 1, dimnames = list(letters[1:6], "s"))
    st <- data.frame(chr = "1", pos = c(5, 6, 7, 105, 106, 107), Probe = letters[1:6])
    red <- suppressMessages(reduce_to_regions(beta, st, rg, min_CpGs = 2))
    expect_equal(red[, "s"], c(`1:1-10` = .2, `1:100-110` = .8))
})

test_that("reduce_to_regions requires whole coordinates and never names regions with scientific notation", {
    beta <- matrix(c(.1, .2, .3), 3, 1, dimnames = list(letters[1:3], "s"))
    st <- data.frame(chr = "1", pos = 4e7 + c(1, 2, 3), Probe = letters[1:3])
    rg <- data.frame(chr = "1", start = 4e7, end = 5e7)
    capture.output(red <- suppressMessages(reduce_to_regions(beta, st, rg)))
    expect_equal(red[, "s"], .2, ignore_attr = TRUE)
    expect_equal(rownames(red), "1:40000000-50000000")
    reduce <- function(...) suppressMessages(reduce_to_regions(beta, ...))
    expect_error(reduce(transform(st, pos = pos + .5), rg), "cpg_sites must be whole numbers \\(found 3")
    expect_error(reduce(st, transform(rg, start = start + .5)), "Start coordinates of cpg_regions")
    expect_error(reduce(st, transform(rg, end = end + .5)), "End coordinates of cpg_regions")
    expect_error(reduce(transform(st, pos = as.character(pos)), rg), "must be numeric")
})
