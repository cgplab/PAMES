#' Illumina 27k BeadChip mapped to Genome Reference hg19
#'
#' Reference table for \code{\link{find_informative_sites}}.
#' @source \url{https://emea.support.illumina.com/}
"illumina27k_hg19"

#' Illumina 27k BeadChip mapped to Genome Reference hg38
#'
#' Reference table for \code{\link{find_informative_sites}}.
#' @source \url{https://emea.support.illumina.com/}
"illumina27k_hg38"

#' Illumina 450k BeadChip mapped to Genome Reference hg19
#'
#' Reference table for \code{\link{find_informative_sites}}.
#' @source \url{https://emea.support.illumina.com/}
"illumina450k_hg19"

#' Illumina 450k BeadChip mapped to Genome Reference hg38
#'
#' Reference table for \code{\link{find_informative_sites}}.
#' @source \url{https://emea.support.illumina.com/}
"illumina450k_hg38"

#' Illumina Tumor Toy data
#'
#' Example of tumor beta values from Illumina BeadChip
"tumor_toy_data"

#' Illumina Control Toy data
#'
#' Example of control beta values from Illumina BeadChip
"control_toy_data"

#' CpG islands (hg19)
#'
#' CpG islands of the UCSC \code{cpgIslandExt} track for the hg19 (GRCh37)
#' assembly, downloaded on 2016-03-01. Only chromosomes 1-22, X and Y.
#'
#' \code{cpg_islands} is an alias of \code{cpg_islands_hg19}, kept for
#' backward compatibility.
#'
#' @format A tibble with 26,662 rows and 4 columns:
#' \describe{
#'   \item{chr}{chromosome, without the "chr" prefix (e.g. "1", "X")}
#'   \item{start}{start position, as in the UCSC table (0-based)}
#'   \item{end}{end position (1-based, inclusive)}
#'   \item{id}{island name, "CpG:" followed by the number of CpGs in the island}
#' }
#' @seealso \code{\link{cpg_islands_hg38}}
#' @source \url{https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cpgIslandExt.txt.gz}
"cpg_islands_hg19"

#' @rdname cpg_islands_hg19
#' @format NULL
"cpg_islands"

#' CpG islands (hg38)
#'
#' CpG islands of the UCSC \code{cpgIslandExt} track for the hg38 (GRCh38)
#' assembly. Only chromosomes 1-22, X and Y (islands on alternative haplotypes,
#' fix patches, unlocalized and unplaced contigs are excluded).
#'
#' @format A tibble with 27,949 rows and 4 columns:
#' \describe{
#'   \item{chr}{chromosome, without the "chr" prefix (e.g. "1", "X")}
#'   \item{start}{start position, as in the UCSC table (0-based)}
#'   \item{end}{end position (1-based, inclusive)}
#'   \item{id}{island name, "CpG:" followed by the number of CpGs in the island}
#' }
#' @seealso \code{\link{cpg_islands_hg19}}
#' @source \url{https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz}
"cpg_islands_hg38"

#' BS-Seq Toy data
#'
#' Example of tumor (columns 1-10) and control (columns 11-20) beta values
#' (range 0-1) from Bisulphite Sequencing
"bs_seq_toy_matrix"

#' BS-Seq Toy sites
#'
#' Example of data.frame with location of CpG sites
"bs_seq_toy_sites"
