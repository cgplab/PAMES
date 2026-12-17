# Replace each row of make_synthetic() with a region of 3 CpG sites whose mean is
# the original beta-value
make_synthetic_regions <- function() {
    d <- make_synthetic()
    n <- nrow(d$tumor)
    idx <- rep(seq_len(n), each = 3)
    shift <- rep(c(-.01, 0, .01), n)
    expand <- function(x) {
        x <- x[idx, ] + shift
        rownames(x) <- paste0("cpg_", seq_along(idx))
        x
    }
    start <- d$ref$Genomic_Coordinate
    list(tumor = expand(d$tumor), control = expand(d$control),
         ref = data.frame(chr = "1", pos = start[idx] + c(10, 20, 30),
                          Probe = paste0("cpg_", seq_along(idx))),
         regions = data.frame(chr = "1", start = start, end = start + 100))
}

test_that("run_PAMES (sites) is equivalent to the single steps", {
    d <- make_synthetic()
    res <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref))
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    sites <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref))
    purity <- suppressMessages(get_purity(d$tumor, sites))
    expect_gt(nrow(sites), 0)
    expect_identical(res, list(purity = purity, info_sites = sites, auc = auc))
})

test_that("run_PAMES (regions) is equivalent to the single steps", {
    d <- make_synthetic_regions()
    capture.output(suppressMessages({
        res <- run_PAMES(d$tumor, d$control, d$ref, cpg_regions = d$regions)
        tumor <- reduce_to_regions(d$tumor, d$ref, d$regions)
        control <- reduce_to_regions(d$control, d$ref, d$regions)
        auc <- get_AUC(tumor, control)
        regions <- find_informative_regions(tumor, control, auc)
        purity <- get_purity(tumor, regions)
    }))
    expect_gt(nrow(regions), 0)
    expect_identical(res, list(purity = purity, info_sites = regions, auc = auc))
})

test_that("run_PAMES passes arguments on", {
    d <- make_synthetic()
    res <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref, max_sites = 3, method = "hypo"))
    expect_equal(res$info_sites$Probe, c("hypo_m0", "hypo_m1", "hypo_m2"))
    res <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref, method = "hyper", min_distance = 1.5e7))
    expect_equal(res$info_sites$Probe, c("hyper_m0", "hyper_m2"))

    r <- make_synthetic_regions()
    capture.output(res <- suppressMessages(run_PAMES(r$tumor, r$control, r$ref,
                                                     cpg_regions = r$regions, max_sites = 1, method = "hyper")))
    expect_equal(res$info_sites$Probe, "1:40000000-40000100") # hyper_m0

    # a missing value excludes a site, unless max_NA_data allows it
    d$tumor["hyper_m0", 20] <- NA
    strict <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref))
    loose <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref, max_NA_data = .1))
    expect_false("hyper_m0" %in% strict$info_sites$Probe)
    expect_true("hyper_m0" %in% loose$info_sites$Probe)
})

test_that("run_PAMES warns when no informative site is found", {
    d <- make_synthetic()
    bg <- grep("^bg_", rownames(d$tumor))
    expect_warning(res <- suppressMessages(run_PAMES(d$tumor[bg, ], d$control[bg, ], d$ref[bg, ])),
                   "None of the informative sites")
    expect_true(all(is.na(res$purity$Purity)))
})

test_that("run_PAMES checks its input", {
    d <- make_synthetic_regions()
    run <- function(...) capture.output(suppressMessages(run_PAMES(...)))
    expect_error(run(d$tumor, d$control, d$ref, cpg_regions = "islands"), "must be a data.frame")
    expect_error(run(d$tumor, d$control, transform(d$ref, pos = pos + .5)), "whole numbers")
    expect_error(run(d$tumor, d$control, d$ref, cpg_regions = transform(d$regions, end = end + .5)), "whole numbers")
    expect_error(run(d$tumor, d$control, d$ref[-1, c("chr", "pos")]), "same number of rows")
    expect_error(run(d$tumor, d$control, transform(d$ref, Probe = paste0(Probe, "x"))), "None of the row names")
    expect_error(run(d$tumor, d$control[-1, ], d$ref), "same number of rows")
    expect_error(run(d$tumor, d$control[rev(seq_len(nrow(d$control))), ], d$ref), "same row names")
    expect_error(run(d$tumor, d$control, d$ref, max_sites = 5), "not even")
    expect_error(run(d$tumor, d$control, d$ref, min_CpGs = 4, cpg_regions = d$regions),
                 "No usable regions")
    expect_error(run(d$tumor, d$control, d$ref,
                     cpg_regions = data.frame(chr = "1", start = 1, end = 2)), "No CpG site overlaps")
})

test_that("run_PAMES recovers the known purity of BS-Seq toy data", {
    purity <- c(.30, .95, .55, .70, .40, .85, .20, .60, .75, .50)
    capture.output(res <- suppressMessages(run_PAMES(bs_seq_toy_matrix[, 1:10], bs_seq_toy_matrix[, 11:20],
                                                     bs_seq_toy_sites, cpg_regions = cpg_islands_hg19)))
    expect_equal(as.vector(table(res$info_sites$Region_type)), c(10, 10))
    expect_lt(max(abs(res$purity$Purity - purity)), .05)
})

test_that("toy data match the tables of probes and CpG islands", {
    expect_identical(rownames(tumor_toy_data), rownames(control_toy_data))
    expect_true(all(rownames(tumor_toy_data) %in% illumina27k_hg19$Probe))
    expect_true(all(rownames(tumor_toy_data) %in% illumina27k_hg38$Probe))
    expect_identical(rownames(bs_seq_toy_matrix), bs_seq_toy_sites$Probe)
    capture.output(red <- suppressMessages(reduce_to_regions(control_toy_data, illumina27k_hg19, cpg_islands_hg19)))
    expect_gte(sum(rowSums(!is.na(red)) > 0), 200)
})

test_that("run_PAMES recovers the known purity of Illumina toy data", {
    purity <- seq(.20, .96, by = .04)
    run <- function(...) {
        capture.output(res <- suppressMessages(run_PAMES(tumor_toy_data, control_toy_data, ...)))
        res
    }
    for (res in list(run(illumina27k_hg19),
                     run(illumina27k_hg38),
                     run(illumina27k_hg19, cpg_regions = cpg_islands_hg19),
                     run(illumina27k_hg38, cpg_regions = cpg_islands_hg38))) {
        expect_equal(nrow(res$info_sites), 20)
        expect_equal(sum(res$info_sites[[2]] == "hyper"), 10)
        expect_lt(max(abs(res$purity$Purity - purity)), .05)
    }
})
