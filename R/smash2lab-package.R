#' smash2lab: aggregate, compare and visualize sourmash sketches
#'
#' smash2lab picks up where the sourmash functions of
#' [sra2lab](https://github.com/bjklab/sra2lab) (`smash_runs()`,
#' `smash_stream()`, `smash_local()`) leave off. Its core functions are:
#' \describe{
#'   \item{[smash_aggregate()]}{read and combine the signature files, keeping
#'     every hash, and join sample metadata (such as the run table from
#'     `sra2lab::get_bioproject_runs()`), recording whether each sample is
#'     a cultured isolate (with its species) or a metagenome, and its
#'     source. [smash_hashes()] gives one row per hash.}
#'   \item{[smash_timeline()]}{plot the cohort's sampling timeline: one row
#'     per subject, one point per sample, coloured by sample source or by
#'     isolate species.}
#'   \item{[smash_heatmap()]}{plot hashes (rows) across subjects, sample
#'     sources and time (columns).}
#'   \item{[smash_compare()] and [smash_compare_plot()]}{compare every pair
#'     of sketches in R, with the similarities of `sourmash compare`, and
#'     plot them as a matrix, a distribution, an ordination or a network.
#'     [smash_read_compare()] reads `sourmash compare` output instead.}
#' }
#'
#' Example sourmash signatures of 18 SRA runs from BioProject PRJNA1556220
#' and the BioProject's run table are installed with the package; see
#' [smash_example()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data %||%
NULL

#' Paths to the example data installed with smash2lab
#'
#' smash2lab ships sourmash signatures of 18 SRA runs from BioProject
#' [PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220) (skin,
#' stool and perirectal swab metagenomes from 7 subjects, five of them
#' sampled 2 to 6 times), and the run table for all 67 runs of the
#' BioProject, as made by `sra2lab::get_bioproject_runs()`. They are the
#' same runs as the example data of the sylph2lab, funprofiler2lab and
#' rgi2lab packages.
#'
#' The runs were sketched with `sra2lab::smash_stream()` at k = 31 and
#' k = 51 (scaled = 1000, seed = 42, with abundances), one file per run and
#' k-mer size. To keep the package
#' small, the shipped sketches keep only hashes seen at least twice (as
#' `smash_aggregate(min_abundance = 2)` would) and are downsampled to
#' scaled = 10000 (as `smash_aggregate(downsample = 10000)` would), and are
#' named, as sra2lab names signatures, for their parameters (e.g.
#' `SRR41520862_k31_scale10000_seed42_abund.sig.gz`). The scripts that made
#' them are in the package's GitHub repository, under `data-raw/`.
#'
#' smash2lab also ships signatures of 30 cultured bacterial isolates from
#' BioProject [PRJNA1570337](https://www.ncbi.nlm.nih.gov/sra/PRJNA1570337)
#' ("Bacterial isolates from human subjects with a history of MDRO infection
#' and their healthcare environment"): isolates of six species from the
#' throat, stool and perirectal swabs of five subjects and from swabs of
#' their rooms, and the run table for all 239 runs of the BioProject (all
#' isolates, BioSample package "Microbe"). They were sketched at k = 31 and
#' k = 51, scaled = 100 (seed = 42, with abundances); the shipped sketches
#' keep only hashes seen at least five times and are downsampled
#' to scaled = 1000 (e.g.
#' `SRR42080300_k51_scale1000_seed42_abund.sig.gz`).
#'
#' @param which `"signatures"` for the directory of metagenome signature
#'   files, `"runs"` for their run table (CSV), `"isolates"` for the
#'   directory of isolate signature files, or `"isolate_runs"` for their
#'   run table.
#' @return A file path.
#' @export
#' @examples
#' smash_example("signatures")
#' list.files(smash_example("signatures"))
#' smash_example("runs")
#'
#' smash_example("isolates")
#' smash_example("isolate_runs")
smash_example <- function(which = c("signatures", "runs", "isolates",
                                    "isolate_runs")) {
  which <- match.arg(which)
  path <- switch(which,
    signatures = c("extdata", "smash"),
    runs = c("extdata", "PRJNA1556220_runs.csv"),
    isolates = c("extdata", "smash_isolates"),
    isolate_runs = c("extdata", "PRJNA1570337_runs.csv")
  )
  system.file(path[1], path[2], package = "smash2lab", mustWork = TRUE)
}
