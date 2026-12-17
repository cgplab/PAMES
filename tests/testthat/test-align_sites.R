test_that("align_sites matches sites by name", {
    beta <- matrix(.5, 3, 1, dimnames = list(c("a", "b", "c"), "s"))
    ref <- data.frame(chr = "1", pos = 1:3, Probe = c("a", "b", "c"))
    expect_silent(same <- align_sites(beta, ref))
    expect_identical(same, ref)
    expect_silent(shuffled <- align_sites(beta, ref[c(3, 1, 2), ]))
    expect_equal(shuffled, ref)
    # more sites than needed
    expect_equal(align_sites(beta[2:3, , drop = FALSE], ref)$pos, 2:3)
    # missing sites
    expect_message(missing <- align_sites(beta, ref[-2, ]), "1 of 3 sites are not in ref_table")
    expect_equal(missing$pos, c(1, NA, 3))
    expect_equal(missing$Probe, c("a", "b", "c"))
    expect_error(align_sites(beta, transform(ref, Probe = c("x", "y", "z"))), "None of the row names")
    expect_error(align_sites(beta, ref[c(1, 1, 2, 3), ]), "duplicated names")
})

test_that("align_sites without names warns and checks the number of rows", {
    beta <- matrix(.5, 3, 1, dimnames = list(c("a", "b", "c"), "s"))
    ref <- data.frame(chr = "1", pos = 1:3)
    expect_warning(res <- align_sites(beta, ref), "same order")
    expect_equal(res$Probe, c("a", "b", "c"))
    expect_warning(align_sites(unname(beta), transform(ref, Probe = c("a", "b", "c"))), "same order")
    expect_error(align_sites(beta, ref[-1, ]), "same number of rows")
})

test_that("results do not depend on the order of the table of genomic locations", {
    d <- make_synthetic()
    expected <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref))
    shuffled <- suppressMessages(run_PAMES(d$tumor, d$control, d$ref[rev(seq_len(nrow(d$ref))), ]))
    expect_equal(shuffled, expected)

    tumor <- bs_seq_toy_matrix[, 1:10]
    control <- bs_seq_toy_matrix[, 11:20]
    run <- function(ref) {
        capture.output(res <- suppressMessages(run_PAMES(tumor, control, ref, cpg_regions = cpg_islands_hg19[1:1000, ])))
        res
    }
    expect_equal(run(bs_seq_toy_sites[rev(seq_len(nrow(bs_seq_toy_sites))), ]), run(bs_seq_toy_sites))
})

test_that("sites missing from the table of genomic locations are ignored", {
    d <- make_synthetic()
    ref <- d$ref[d$ref$Probe != "hyper_m0", ]
    sites <- suppressMessages(run_PAMES(d$tumor, d$control, ref))$info_sites
    expect_false("hyper_m0" %in% sites$Probe)
    expect_true(all(c("hyper_m1", "hypo_m0") %in% sites$Probe))

    beta <- matrix(c(.9, .1, .2, .3), 4, 1, dimnames = list(letters[1:4], "s"))
    st <- data.frame(chr = "1", pos = 1:3, Probe = letters[2:4])
    rg <- data.frame(chr = "1", start = 1, end = 10)
    capture.output(red <- suppressMessages(reduce_to_regions(beta, st, rg)))
    expect_equal(red[, "s"], .2, ignore_attr = TRUE)
})

test_that("auc must report the same sites as beta-values", {
    d <- make_synthetic()
    auc <- suppressMessages(get_AUC(d$tumor, d$control))
    auc <- auc[rev(seq_len(nrow(auc))), ]
    expect_error(suppressMessages(find_informative_sites(d$tumor, d$control, auc, d$ref)), "same sites")
    expect_error(suppressMessages(find_informative_regions(d$tumor, d$control, auc)), "same sites")
})
