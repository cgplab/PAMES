test_that("find_informative_regions retrieves the most informative regions", {
    d <- make_synthetic()
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    regions <- suppressMessages(find_informative_regions(d$tumor, d$control, auc, max_regions = 4))
    expect_named(regions, c("Probe", "Region_type"))
    expect_equal(regions$Probe, c("hyper_m0", "hyper_m1", "hypo_m0", "hypo_m1"))
    expect_equal(regions$Region_type, rep(c("hyper", "hypo"), each = 2))
    full <- suppressMessages(find_informative_regions(d$tumor, d$control, auc, full_info = TRUE))
    expect_equal(full$Probe[full$Region_type == "hypo"], paste0("hypo_m", 0:3))
})

test_that("find_informative_regions works on toy data", {
    reduced_data <- suppressMessages(reduce_to_regions(bs_seq_toy_matrix, bs_seq_toy_sites, cpg_islands_hg19))
    reduced_tumor <- reduced_data[, 1:10]
    reduced_control <- reduced_data[, 11:20]
    auc <- suppressMessages(get_AUC(reduced_tumor, reduced_control, cores = 2))
    regions <- suppressMessages(find_informative_regions(reduced_tumor, reduced_control, auc,
                                                         cores = 2, percentiles = c(5, 95)))
    expect_s3_class(regions, "data.frame")
})
