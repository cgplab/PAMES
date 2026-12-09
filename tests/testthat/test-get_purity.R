test_that("get_purity recovers known purity", {
    p <- c(s1 = .2, s2 = .5, s3 = .9)
    tumor <- rbind(h1 = p, h2 = p, o1 = 1 - p, bg = .5)
    info <- data.frame(Probe = c("h1", "h2", "o1"), Site_type = c("hyper", "hyper", "hypo"))
    purity <- suppressMessages(get_purity(tumor, info))
    expect_equal(purity$Sample, names(p))
    expect_equal(purity$Purity, unname(p))
})

test_that("get_purity works with one sample and with regions", {
    tumor <- matrix(c(.6, .7, .4), 3, dimnames = list(c("h1", "h2", "o1"), "s1"))
    info <- data.frame(Probe = c("h1", "h2", "o1"), Region_type = c("hyper", "hyper", "hypo"))
    purity <- suppressMessages(get_purity(tumor, info))
    expect_equal(purity$Purity, .6)
})

test_that("get_purity warns when no site is available", {
    tumor <- matrix(.5, 1, 1, dimnames = list("a", "s1"))
    info <- data.frame(Probe = "b", Site_type = "hyper")
    expect_warning(suppressMessages(get_purity(tumor, info)), "None of the informative sites")
})
