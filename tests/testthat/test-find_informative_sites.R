test_that("find_informative_sites retrieves the most informative sites", {
    d <- make_synthetic()
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    sites <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = 4))
    expect_named(sites, c("Probe", "Site_type", "Chromosome", "Genomic_Coordinate"))
    expect_equal(sites$Probe, c("hyper_m0", "hyper_m1", "hypo_m0", "hypo_m1"))
    expect_equal(sites$Site_type, rep(c("hyper", "hypo"), each = 2))
})

test_that("find_informative_sites ranks hypo sites by 1 - AUC", {
    d <- make_synthetic()
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    full <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref, full_info = TRUE))
    expect_equal(full$Probe[full$Site_type == "hypo"], paste0("hypo_m", 0:3))
    expect_equal(full$AUC[full$Site_type == "hypo"], c(1, .95, .9, .85))
    top <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = 2, method = "top"))
    expect_setequal(top$Probe, c("hyper_m0", "hypo_m0"))
    hypo <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = 2, method = "hypo"))
    expect_equal(hypo$Probe, c("hypo_m0", "hypo_m1"))
})

test_that("find_informative_sites skips sites close to a better one", {
    d <- make_synthetic()
    # place hyper_m1 100 bp away from hyper_m0
    d$ref$Genomic_Coordinate[rownames(d$tumor) == "hyper_m1"] <-
        d$ref$Genomic_Coordinate[rownames(d$tumor) == "hyper_m0"] + 100
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    sites <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = 4))
    expect_equal(sites$Probe[sites$Site_type == "hyper"], c("hyper_m0", "hyper_m2"))
})

test_that("find_informative_sites works on toy data", {
    auc <- suppressMessages(get_AUC(tumor_toy_data, control_toy_data, cores = 2))
    sites <- suppressMessages(find_informative_sites(tumor_toy_data, control_toy_data, auc,
                                                     illumina27k_hg19, cores = 2, percentiles = c(5, 95)))
    expect_s3_class(sites, "data.frame")
})

test_that("remove_close_sites compares each site only with kept sites", {
    # sites 600 kb apart, best first: keep every other one
    df <- data.frame(Chromosome = "1", Genomic_Coordinate = c(0, 6e5, 12e5, 18e5, 24e5))
    expect_equal(remove_close_sites(df, 10, 1e6), c(TRUE, FALSE, TRUE, FALSE, TRUE))
    expect_equal(remove_close_sites(df, 2, 1e6), c(TRUE, FALSE, TRUE, FALSE, FALSE))
    # different chromosomes are never too close
    df2 <- data.frame(Chromosome = c("1", "2", "1"), Genomic_Coordinate = c(0, 10, 20))
    expect_equal(remove_close_sites(df2, 10, 1e6), c(TRUE, TRUE, FALSE))
    expect_equal(remove_close_sites(df2[0, ], 10, 1e6), logical(0))
})

test_that("remove_close_sites never keeps sites without location and is not blocked by them", {
    df <- data.frame(Chromosome = c("1", NA, "2", "*", "3", "4"),
                     Genomic_Coordinate = c(1e7, NA, 5e7, -1, 9e7, NA))
    expect_equal(remove_close_sites(df, 10, 1e6), c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
})

test_that("find_informative_sites discards sites without genomic location", {
    d <- make_synthetic()
    d$ref$Chromosome[rownames(d$tumor) == "hyper_m0"] <- NA
    d$ref$Genomic_Coordinate[rownames(d$tumor) == "hypo_m0"] <- -1
    d$ref$Chromosome[rownames(d$tumor) == "hypo_m0"] <- "*"
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    msgs <- capture_messages(sites <- find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = 4))
    expect_true(any(grepl("Discarded 2 candidate sites without genomic location", msgs)))
    expect_equal(sites$Probe, c("hyper_m1", "hyper_m2", "hypo_m1", "hypo_m2"))
})

test_that("min_distance applies to methods 'top', 'hyper' and 'hypo'", {
    d <- make_synthetic()
    pos <- function(p) which(rownames(d$tumor) == p)
    d$ref$Genomic_Coordinate[pos("hyper_m1")] <- d$ref$Genomic_Coordinate[pos("hyper_m0")] + 100
    d$ref$Genomic_Coordinate[pos("hypo_m1")]  <- d$ref$Genomic_Coordinate[pos("hypo_m0")] + 100
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    run <- function(method, n) suppressMessages(
        find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = n, method = method))$Probe
    expect_equal(run("hyper", 2), c("hyper_m0", "hyper_m2"))
    expect_equal(run("hypo", 2), c("hypo_m0", "hypo_m2"))
    expect_setequal(run("top", 4), c("hyper_m0", "hypo_m0", "hyper_m2", "hypo_m2"))
})

test_that("with method 'top', a site close to a better site of the other type is skipped", {
    d <- make_synthetic()
    pos <- function(p) which(rownames(d$tumor) == p)
    # hypo_m0 (AUC 1) sits 50 bp after hyper_m0 (AUC 1): only one of them can be kept
    d$ref$Genomic_Coordinate[pos("hypo_m0")] <- d$ref$Genomic_Coordinate[pos("hyper_m0")] + 50
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    top <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref,
                                                   max_sites = 3, method = "top"))$Probe
    expect_length(top, 3)
    expect_false(all(c("hyper_m0", "hypo_m0") %in% top))
})

test_that("with method 'even', hyper and hypo sites are spaced from each other", {
    d <- make_synthetic()
    pos <- function(p) which(rownames(d$tumor) == p)
    # hypo_m0 (AUC 1) sits 50 bp after hyper_m0 (AUC 1, ranked first)
    d$ref$Genomic_Coordinate[pos("hypo_m0")] <- d$ref$Genomic_Coordinate[pos("hyper_m0")] + 50
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    sites <- suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref, max_sites = 4))
    expect_equal(sites$Probe, c("hyper_m0", "hyper_m1", "hypo_m1", "hypo_m2"))
})

test_that("remove_close_sites respects max_per_type", {
    df <- data.frame(Chromosome = as.character(1:5), Genomic_Coordinate = 1,
                     Site_type = c("hyper", "hyper", "hyper", "hypo", "hypo"))
    expect_equal(remove_close_sites(df, 4, 1e6, max_per_type = 2), c(TRUE, TRUE, FALSE, TRUE, TRUE))
    df$Chromosome[4] <- "1"
    expect_equal(remove_close_sites(df, 4, 1e6, max_per_type = 2), c(TRUE, TRUE, FALSE, FALSE, TRUE))
})

test_that("find_informative_sites requires whole coordinates", {
    d <- make_synthetic()
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    d$ref$Genomic_Coordinate[1] <- 10.5
    expect_error(suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref)), "whole numbers")
})
