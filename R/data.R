#' Illumina 27k BeadChip mapped to Genome Reference hg19
#'
#' Reference table for \code{\link{find_informative_sites}}. One row per CpG
#' (\code{cg}) probe. Genomic coordinates from the Zhou lab InfiniumAnnotation
#' manifests (Zhou et al., Nucleic Acids Res 2017); gene and CpG island
#' annotation from the Bioconductor package \pkg{annotatr}, with
#' genes from UCSC knownGene (\pkg{TxDb.Hsapiens.UCSC.hg19.knownGene}, \pkg{org.Hs.eg.db}) and UCSC CpG islands.
#' @format A data frame with columns:
#' \describe{
#'   \item{Chromosome}{chromosome, without the "chr" prefix (e.g. "1", "X")}
#'   \item{Genomic_Coordinate}{1-based position of the C of the CpG}
#'   \item{Probe}{Illumina probe id}
#'   \item{Gene_Symbol}{symbols of all genes whose \pkg{annotatr} basic gene features
#'     (promoters, 1-5 kb upstream of the TSS, 5'UTRs, exons, introns, 3'UTRs)
#'     overlap the probe, deduplicated and separated by ";" (\code{NA} if none)}
#'   \item{CpG_Feature}{CpG island context: \code{islands}, \code{shores},
#'     \code{shelves} or \code{inter} (open sea)}
#' }
#' Probes without a genomic location have \code{NA} annotation.
#' @source \url{https://github.com/zhou-lab/InfiniumAnnotationV1},
#'   \url{https://bioconductor.org/packages/annotatr}
"illumina27k_hg19"

#' Illumina 27k BeadChip mapped to Genome Reference hg38
#'
#' Reference table for \code{\link{find_informative_sites}}. One row per CpG
#' (\code{cg}) probe. Genomic coordinates from the Zhou lab InfiniumAnnotation
#' manifests (Zhou et al., Nucleic Acids Res 2017); gene and CpG island
#' annotation from the Bioconductor package \pkg{annotatr}, with
#' genes from UCSC knownGene (\pkg{TxDb.Hsapiens.UCSC.hg38.knownGene}, \pkg{org.Hs.eg.db}) and UCSC CpG islands.
#' @format A data frame with columns:
#' \describe{
#'   \item{Chromosome}{chromosome, with the "chr" prefix (e.g. "chr1", "chrX")}
#'   \item{Genomic_Coordinate}{1-based position of the C of the CpG}
#'   \item{Probe}{Illumina probe id}
#'   \item{Gene_Symbol}{symbols of all genes whose \pkg{annotatr} basic gene features
#'     (promoters, 1-5 kb upstream of the TSS, 5'UTRs, exons, introns, 3'UTRs)
#'     overlap the probe, deduplicated and separated by ";" (\code{NA} if none)}
#'   \item{CpG_Feature}{CpG island context: \code{islands}, \code{shores},
#'     \code{shelves} or \code{inter} (open sea)}
#' }
#' Probes without a genomic location have \code{NA} annotation.
#' @source \url{https://github.com/zhou-lab/InfiniumAnnotationV1},
#'   \url{https://bioconductor.org/packages/annotatr}
"illumina27k_hg38"

#' Illumina 450k BeadChip mapped to Genome Reference hg19
#'
#' Reference table for \code{\link{find_informative_sites}}. One row per CpG
#' (\code{cg}) probe. Genomic coordinates from the Zhou lab InfiniumAnnotation
#' manifests (Zhou et al., Nucleic Acids Res 2017); gene and CpG island
#' annotation from the Bioconductor package \pkg{annotatr}, with
#' genes from UCSC knownGene (\pkg{TxDb.Hsapiens.UCSC.hg19.knownGene}, \pkg{org.Hs.eg.db}) and UCSC CpG islands.
#' @format A data frame with columns:
#' \describe{
#'   \item{Chromosome}{chromosome, without the "chr" prefix (e.g. "1", "X")}
#'   \item{Genomic_Coordinate}{1-based position of the C of the CpG}
#'   \item{Probe}{Illumina probe id}
#'   \item{Gene_Symbol}{symbols of all genes whose \pkg{annotatr} basic gene features
#'     (promoters, 1-5 kb upstream of the TSS, 5'UTRs, exons, introns, 3'UTRs)
#'     overlap the probe, deduplicated and separated by ";" (\code{NA} if none)}
#'   \item{CpG_Feature}{CpG island context: \code{islands}, \code{shores},
#'     \code{shelves} or \code{inter} (open sea)}
#' }
#' Probes without a genomic location have \code{NA} annotation.
#' @source \url{https://github.com/zhou-lab/InfiniumAnnotationV1},
#'   \url{https://bioconductor.org/packages/annotatr}
"illumina450k_hg19"

#' Illumina 450k BeadChip mapped to Genome Reference hg38
#'
#' Reference table for \code{\link{find_informative_sites}}. One row per CpG
#' (\code{cg}) probe. Genomic coordinates from the Zhou lab InfiniumAnnotation
#' manifests (Zhou et al., Nucleic Acids Res 2017); gene and CpG island
#' annotation from the Bioconductor package \pkg{annotatr}, with
#' genes from UCSC knownGene (\pkg{TxDb.Hsapiens.UCSC.hg38.knownGene}, \pkg{org.Hs.eg.db}) and UCSC CpG islands.
#' @format A data frame with columns:
#' \describe{
#'   \item{Chromosome}{chromosome, with the "chr" prefix (e.g. "chr1", "chrX")}
#'   \item{Genomic_Coordinate}{1-based position of the C of the CpG}
#'   \item{Probe}{Illumina probe id}
#'   \item{Gene_Symbol}{symbols of all genes whose \pkg{annotatr} basic gene features
#'     (promoters, 1-5 kb upstream of the TSS, 5'UTRs, exons, introns, 3'UTRs)
#'     overlap the probe, deduplicated and separated by ";" (\code{NA} if none)}
#'   \item{CpG_Feature}{CpG island context: \code{islands}, \code{shores},
#'     \code{shelves} or \code{inter} (open sea)}
#' }
#' Probes without a genomic location have \code{NA} annotation.
#' @source \url{https://github.com/zhou-lab/InfiniumAnnotationV1},
#'   \url{https://bioconductor.org/packages/annotatr}
"illumina450k_hg38"

#' Illumina Tumor Toy data
#'
#' Simulated beta values (range 0-1) of 5,000 CpG sites in 20 tumor samples from
#' Illumina 27k BeadChip.
#'
#' Row names are real Illumina probe ids, reported by column \code{Probe} of
#' \code{\link{illumina27k_hg19}} and \code{\link{illumina27k_hg38}}. 221 CpG
#' islands of \code{\link{cpg_islands_hg19}} include at least 3 probes, so that
#' data can be reduced to regions with \code{\link{reduce_to_regions}}.
#'
#' Informative sites are all the probes of 40 of these islands (20 hyper- and 20
#' hypo-methylated) and 100 other probes (50 hyper- and 50 hypo-methylated).
#' Beta values are simulated: they tell nothing about the real methylation of
#' these sites.
#'
#' The simulated purities of samples \code{tumor_1}, ..., \code{tumor_20} are
#' \code{seq(0.20, 0.96, by = 0.04)}.
#' @seealso \code{\link{control_toy_data}}
"tumor_toy_data"

#' Illumina Control Toy data
#'
#' Simulated beta values (range 0-1) of 10 control samples from Illumina 27k
#' BeadChip, with the same CpG sites of \code{\link{tumor_toy_data}}.
#' @seealso \code{\link{tumor_toy_data}}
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
#'   \item{n_sites}{number of CpG sites in the island (UCSC "name" field,
#'     \code{"CpG: <n>"}). Up to PAMES v3.x this column was called \code{id}, but
#'     it is not an identifier: \code{\link{reduce_to_regions}} used it as region
#'     name, so different islands with the same number of sites were merged.}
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
#'   \item{n_sites}{number of CpG sites in the island (UCSC "name" field,
#'     \code{"CpG: <n>"}). Up to PAMES v3.x this column was called \code{id}, but
#'     it is not an identifier: \code{\link{reduce_to_regions}} used it as region
#'     name, so different islands with the same number of sites were merged.}
#' }
#' @seealso \code{\link{cpg_islands_hg19}}
#' @source \url{https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz}
"cpg_islands_hg38"

#' BS-Seq Toy data
#'
#' Example of tumor (columns 1-10) and control (columns 11-20) beta values
#' (range 0-1) from Bisulphite Sequencing. Data are simulated: 3-6 CpG sites for
#' each of the first 1,000 CpG islands of \code{\link{cpg_islands_hg19}}, 40 of
#' which are informative (20 hyper- and 20 hypo-methylated).
#'
#' The simulated purities of the 10 tumor samples are 0.30, 0.95, 0.55, 0.70,
#' 0.40, 0.85, 0.20, 0.60, 0.75 and 0.50.
"bs_seq_toy_matrix"

#' BS-Seq Toy sites
#'
#' Example of data.frame with location of CpG sites (columns \code{chr} and
#' \code{pos}) and their names (column \code{Probe}, matching the row names of
#' \code{\link{bs_seq_toy_matrix}}).
"bs_seq_toy_sites"
