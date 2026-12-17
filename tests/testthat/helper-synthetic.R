# Synthetic data with known informative sites.
# Rows "hyper_m<k>" / "hypo_m<k>": informative sites where k tumors overlap the
# controls, so AUC = (20-k)/20 for hyper and k/20 for hypo (i.e. lower k = more
# informative). Rows are stored weakest-first to check that ranking works.
make_synthetic <- function(n_background = 40, seed = 1) {
    set.seed(seed)
    n_t <- 20; n_c <- 20
    ks <- 3:0
    hyper_t <- t(sapply(ks, function(k) { x <- seq(.35, .95, length.out = n_t); x[seq_len(k)] <- .02; x }))
    hyper_c <- matrix(runif(length(ks) * n_c, .05, .15), length(ks))
    hypo_t  <- t(sapply(ks, function(k) { x <- seq(.05, .65, length.out = n_t); x[n_t + 1 - seq_len(k)] <- .98; x }))
    hypo_c  <- matrix(runif(length(ks) * n_c, .85, .95), length(ks))
    bg_t <- matrix(runif(n_background * n_t, .3, .7), n_background)
    bg_c <- matrix(runif(n_background * n_c, .3, .7), n_background)
    probes <- c(paste0("hyper_m", ks), paste0("hypo_m", ks), paste0("bg_", seq_len(n_background)))
    tumor <- rbind(hyper_t, hypo_t, bg_t)
    control <- rbind(hyper_c, hypo_c, bg_c)
    dimnames(tumor) <- list(probes, paste0("t", seq_len(n_t)))
    dimnames(control) <- list(probes, paste0("c", seq_len(n_c)))
    ref <- data.frame(Chromosome = "1", Genomic_Coordinate = seq_along(probes) * 1e7, Probe = probes)
    list(tumor = tumor, control = control, ref = ref)
}
