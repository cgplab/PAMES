test_that("get_AUC returns correct AUC values", {
    tumor   <- rbind(up = c(.8, .9, .7), down = c(.1, .2, .1), tie = c(.5, .5, .5))
    control <- rbind(up = c(.1, .2, .3), down = c(.6, .7, .8), tie = c(.5, .5, .5))
    colnames(tumor) <- paste0("t", 1:3); colnames(control) <- paste0("c", 1:3)
    auc <- suppressMessages(get_AUC(tumor, control))
    expect_s3_class(auc, "data.frame")
    expect_equal(auc$Probe, c("up", "down", "tie"))
    expect_equal(auc$AUC, c(1, 0, .5))
})

test_that("get_AUC skips sites with too many missing values", {
    tumor   <- rbind(a = c(.9, .8, NA, .7), b = c(.9, .8, .7, .6))
    control <- rbind(a = c(.1, .2, .1, .2), b = c(.1, .2, .1, .2))
    auc0 <- suppressMessages(get_AUC(tumor, control, max_NA_data = 0))
    expect_equal(auc0$AUC, c(NA, 1))
    auc_half <- suppressMessages(get_AUC(tumor, control, max_NA_data = .5))
    expect_equal(auc_half$AUC, c(1, 1))
    full <- suppressMessages(get_AUC(tumor, control, full_info = TRUE))
    expect_named(full, c("Probe", "AUC", "tumor_NA_fraction", "control_NA_fraction"))
    expect_equal(full$tumor_NA_fraction, c(.25, 0))
})

test_that("single_AUC returns NA when a class has no data", {
    expect_true(is.na(single_AUC(c(NA, NA, .1, .2), c(TRUE, TRUE, FALSE, FALSE))))
})

test_that("get_AUC rejects percentages", {
    m <- matrix(c(10, 90), 1, dimnames = list("a", NULL))
    expect_error(suppressMessages(get_AUC(m, m)), "beta-values")
})

test_that("get_AUC works on toy data", {
    auc <- suppressMessages(get_AUC(tumor_toy_data, control_toy_data, cores = 2))
    expect_equal(nrow(auc), nrow(tumor_toy_data))
    expect_true(all(auc$AUC >= 0 & auc$AUC <= 1, na.rm = TRUE))
})
