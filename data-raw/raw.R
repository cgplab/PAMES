library(tidyverse)
library(magrittr)
library(devtools)
library(annotatr)
library(GenomicRanges)

# Illumina 27k / 450k probe tables
# Probes and coordinates: Zhou lab InfiniumAnnotation manifests (Zhou et al., NAR 2017),
#   https://github.com/zhou-lab/InfiniumAnnotationV1/tree/main/Anno (HM27/, HM450/), downloaded 2026-12-10.
#   Only "cg" probes. CpG_beg is 0-based, so Genomic_Coordinate = CpG_beg + 1 (the C of the CpG, 1-based).
#   Chromosome: hg19 without "chr" prefix, hg38 with it.
# Annotation from the Bioconductor package annotatr (strand ignored; version printed below):
#   Gene_Symbol: deduplicated, sorted symbols of all genes whose hg19/hg38 "basicgenes" features
#                (1to5kb, promoters, 5UTRs, exons, introns, 3UTRs; UCSC knownGene + org.Hs.eg.db)
#                overlap the probe, separated by ";"; NA if none.
#   CpG_Feature: islands, shores, shelves or inter (open sea), from annotatr "cpgs" (UCSC CpG islands).
#   Probes without a location have NA annotation.
# Before v4.0.0 the tables came from TCGA/GDC single-sample beta-value files
#   (illumina{27k,450k}_hg{19,38}.txt.gz, downloaded 2017), kept for reference only.
message("annotatr ", packageVersion("annotatr"))

cpg_levels <- c("islands", "shores", "shelves", "inter")
collapse_unique <- function(x) {
  x <- unique(na.omit(x))
  if (length(x)) paste(x, collapse = ";") else NA_character_
}

build_illumina <- function(manifest, genome) {
  probes <- read_tsv(manifest, col_types = cols(.default = "c")) %>%
    dplyr::rename(any_of(c(Probe_ID = "probeID"))) %>%
    filter(startsWith(Probe_ID, "cg")) %>%
    transmute(Chromosome = CpG_chrm, Genomic_Coordinate = as.numeric(CpG_beg) + 1, Probe = Probe_ID) %>%
    arrange(Probe)
  located <- filter(probes, !is.na(Chromosome), !is.na(Genomic_Coordinate))
  gr <- GRanges(located$Chromosome, IRanges(located$Genomic_Coordinate, width = 1), Probe = located$Probe)
  annotations <- build_annotations(genome, paste0(genome, c("_basicgenes", "_cpgs")))
  annotated <- annotate_regions(gr, annotations = annotations, ignore.strand = TRUE, quiet = TRUE) %>%
    as_tibble() %>%
    mutate(cpg = factor(str_extract(annot.type, "(?<=_cpg_).*"), cpg_levels)) %>%
    group_by(Probe) %>%
    summarise(Gene_Symbol = collapse_unique(sort(annot.symbol)),
              CpG_Feature = collapse_unique(as.character(sort(cpg))),
              .groups = "drop")
  probes %>%
    left_join(annotated, by = "Probe") %>%
    mutate(Chromosome = if (genome == "hg19") str_remove(Chromosome, "^chr") else Chromosome)
}

illumina27k_hg19  <- build_illumina("HM27.hg19.manifest.tsv.gz", "hg19")
illumina450k_hg19 <- build_illumina("HM450.hg19.manifest.tsv.gz", "hg19")
illumina27k_hg38  <- build_illumina("HM27.hg38.manifest.tsv.gz", "hg38")
illumina450k_hg38 <- build_illumina("HM450.hg38.manifest.tsv.gz", "hg38")
use_data(illumina27k_hg19, illumina450k_hg19, illumina27k_hg38, illumina450k_hg38, overwrite = TRUE)

# CpG islands (UCSC cpgIslandExt; coordinates as in the UCSC table: 0-based start, 1-based end)
# The 4th column is the UCSC "name" field, "CpG: <n>", i.e. the number of CpG sites in the island.
# Up to v3.x it was distributed as `id`, but it is not a unique identifier: reduce_to_regions used it
# as region name, so different islands with the same number of sites got the same name and were merged.
# It is now an integer column `n_sites`.
n_sites <- function(name) as.integer(str_extract(name, "[0-9]+$"))
# hg19: previously distributed as `cpg_islands` (downloaded 2016-03-01)
load("../data/cpg_islands.rda")
cpg_islands_hg19 <- tibble(chr = cpg_islands[[1]], start = cpg_islands[[2]], end = cpg_islands[[3]],
                           n_sites = n_sites(cpg_islands[[4]]))
cpg_islands <- cpg_islands_hg19
# hg38: downloaded from https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz
# keep only chr1-22, X, Y; same format as cpg_islands_hg19
cpg_islands_hg38 <- read_tsv("cpgIslandExt.hg38.bed", col_names = c("chr", "start", "end", "name"),
                             col_types = "ciic") %>%
  filter(grepl("^chr([0-9]+|X|Y)$", chr)) %>%
  transmute(chr, start, end, n_sites = n_sites(name)) %>%
  arrange(factor(chr, levels = str_c("chr", c(1:22, "X", "Y"))), start)
use_data(cpg_islands_hg19, cpg_islands_hg38, cpg_islands, overwrite = TRUE)

# Illumina toy data: simulated beta-values of 5,000 real probes of the 27k BeadChip
# All probes of the CpG islands with at least 3 probes (usable by reduce_to_regions) + random ones.
# Informative probes: all those of 20 hyper- and 20 hypo-methylated islands, 50 hyper-methylated probes in
# other islands and 50 hypo-methylated probes in open sea. Their tumor scores depend on the purity of the
# sample (illumina_toy_purity, reported in the documentation of tumor_toy_data).
# The other probes have the same distribution in tumors and controls (low in islands, high in open sea).
set.seed(27)
illumina_toy_purity <- seq(.20, .96, by = .04)
n_tumors <- length(illumina_toy_purity)
n_controls <- 10
island_hits <- findOverlaps(GRanges(illumina27k_hg19$Chromosome, IRanges(illumina27k_hg19$Genomic_Coordinate, width = 1)),
                            GRanges(cpg_islands_hg19$chr, IRanges(cpg_islands_hg19$start, cpg_islands_hg19$end)))
island_probes <- split(queryHits(island_hits), subjectHits(island_hits))
island_probes <- island_probes[lengths(island_probes) >= 3]
others <- setdiff(seq_len(nrow(illumina27k_hg19)), unlist(island_probes))
toy_idx <- sort(c(unlist(island_probes, use.names = FALSE), sample(others, 5000 - length(unlist(island_probes)))))
toy_feature <- illumina27k_hg19$CpG_Feature[toy_idx]
in_island <- toy_idx %in% unlist(island_probes)
informative_islands <- sample(length(island_probes), 40)
toy_type <- rep("background", length(toy_idx))
toy_type[toy_idx %in% unlist(island_probes[informative_islands[1:20]])] <- "hyper"
toy_type[toy_idx %in% unlist(island_probes[informative_islands[21:40]])] <- "hypo"
toy_type[sample(which(!in_island & toy_feature == "islands"), 50)] <- "hyper"
toy_type[sample(which(!in_island & toy_feature == "inter"), 50)] <- "hypo"
# background: mean score of each probe + noise
n_toy <- length(toy_idx)
n_samples <- n_tumors + n_controls
background_mean <- ifelse(toy_feature == "islands", rbeta(n_toy, 2, 18),
                          ifelse(toy_feature == "inter", rbeta(n_toy, 12, 4), rbeta(n_toy, 2, 2)))
toy_scores <- background_mean + matrix(rnorm(n_toy*n_samples, sd = .04), n_toy)
toy_scores <- pmin(pmax(toy_scores, 0.01), 0.99)
# missing values: some failed probes and some random values (background only)
toy_scores[toy_type == "background", ][runif(sum(toy_type == "background")*n_samples) < .001] <- NA
toy_scores[sample(which(toy_type == "background"), 50), ] <- NA
# informative probes: mean scores range from 0.03 (unmethylated) to 0.97 (methylated)
methylated <- matrix(c(illumina_toy_purity, rep(0, n_controls)), n_toy, n_samples, byrow = TRUE)
methylated[toy_type == "hypo", ] <- 1 - methylated[toy_type == "hypo", ]
informative_scores <- 0.03 + 0.94*methylated + matrix(runif(n_toy*n_samples, -.02, .02), n_toy)
toy_scores[toy_type != "background", ] <- informative_scores[toy_type != "background", ]
toy_scores <- round(toy_scores, 2)
dimnames(toy_scores) <- list(illumina27k_hg19$Probe[toy_idx],
                             c(paste0("tumor_", seq_len(n_tumors)), paste0("control_", seq_len(n_controls))))
tumor_toy_data <- toy_scores[, seq_len(n_tumors)]
control_toy_data <- toy_scores[, n_tumors + seq_len(n_controls)]
use_data(tumor_toy_data, control_toy_data, overwrite = TRUE)

# BS-seq toy data: N islands, 3-6 random sites per island, nsamples tumors and controls
# Most islands have the same mean score in all tumors (and in all controls), so they are not informative.
# 20 hyper- and 20 hypo-methylated islands are informative: controls are (un)methylated and tumor scores
# depend on the purity of the sample (toy_purity, reported in the documentation of bs_seq_toy_matrix)
N <- 1000
nsamples <- 10
toy_purity <- c(.30, .95, .55, .70, .40, .85, .20, .60, .75, .50)
hyper_islands <- seq(25, N, by = 50)
hypo_islands <- seq(50, N, by = 50)
bs_seq_tumor_toy_matrix <- c()
bs_seq_control_toy_matrix <- c()
cpg_sites <- c()
for (i in seq_len(N)) {
  island <- cpg_islands_hg19[i, ]
  set.seed(i)
  nrows <- sample(3:6, 1)
  set.seed(i)
  pos <- sample(seq(island$start, island$end), nrows)
  set.seed(i)
  m <- sample(c(0.1, 0.2, 0.5, 0.8, 0.9), 1) # mean score
  set.seed(i)
  tumors <- matrix(abs(runif(nsamples*nrows, m-0.05, m+0.05)), byrow = TRUE, nrow = nrows)
  set.seed(-i)
  m <- sample(c(0.1, 0.2, 0.5, 0.8, 0.9), 1)
  set.seed(-i)
  controls <- matrix(abs(runif(nsamples*nrows, m-0.05, m+0.05)), nrow = nrows)
  if (i %in% c(hyper_islands, hypo_islands)) {
    set.seed(i)
    noise <- matrix(runif(2*nsamples*nrows, -0.04, 0.04), nrow = nrows)
    m <- if (i %in% hyper_islands) c(toy_purity, rep(0, nsamples)) else c(1 - toy_purity, rep(1, nsamples))
    # mean scores range from 0.05 (unmethylated) to 0.95 (methylated)
    scores <- 0.05 + 0.9 * matrix(m, nrow = nrows, ncol = 2*nsamples, byrow = TRUE) + noise
    tumors <- scores[, seq_len(nsamples)]
    controls <- scores[, nsamples + seq_len(nsamples)]
  }
  bs_seq_tumor_toy_matrix <- rbind(bs_seq_tumor_toy_matrix, tumors)
  bs_seq_control_toy_matrix <- rbind(bs_seq_control_toy_matrix, controls)
  cpg_sites <- c(cpg_sites, pos)
}
bs_seq_toy_sites <- tibble(chr = "1", pos = cpg_sites, Probe = paste0("chr1_", cpg_sites))
dimnames(bs_seq_tumor_toy_matrix) <- list(paste0("chr1_", cpg_sites), paste0("tumor", seq_len(nsamples)))
dimnames(bs_seq_control_toy_matrix) <- list(paste0("chr1_", cpg_sites), paste0("control", seq_len(nsamples)))
bs_seq_toy_matrix <- round(cbind(bs_seq_tumor_toy_matrix, bs_seq_control_toy_matrix), 2)
use_data(bs_seq_toy_matrix, bs_seq_toy_sites, overwrite = TRUE)
