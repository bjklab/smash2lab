#' Compare sourmash sketches in R
#'
#' Compares every pair of sketches from [smash_aggregate()], computing the
#' same similarities as `sourmash compare`, in R, from the hashes. sourmash
#' itself is not needed; [smash_read_compare()] reads the output of
#' `sourmash compare` instead, if you have run it.
#'
#' For two sketches \eqn{A} and \eqn{B} (sets of hashes), with
#' \eqn{|A \cap B|} hashes in common (`n_shared`):
#' \describe{
#'   \item{`jaccard`}{\eqn{|A \cap B| / |A \cup B|}, the Jaccard similarity
#'     (`sourmash compare --ignore-abundance`). Symmetric.}
#'   \item{`containment`}{\eqn{|A \cap B| / |A|}: the fraction of
#'     `sample_1`'s hashes found in `sample_2` (how much of `sample_1` is
#'     contained in `sample_2`). Directional: an isolate is contained in a
#'     metagenome it came from, but not the reverse. `sourmash compare
#'     --containment` reports the same values, with `sample_2` as the row
#'     and `sample_1` as the column.}
#'   \item{`max_containment`, `avg_containment`}{the larger and the mean of
#'     the two containments (`--max-containment`, `--avg-containment`).
#'     Symmetric.}
#'   \item{`angular_similarity`}{for sketches with abundances, \eqn{1 - 2
#'     \theta / \pi}, where \eqn{\theta} is the angle between the two
#'     sketches' abundance vectors: what `sourmash compare` reports for
#'     sketches with abundances. `NA` otherwise.}
#'   \item{`jaccard_ani`, `containment_ani`, `max_containment_ani`,
#'     `avg_containment_ani`}{average nucleotide identity (ANI) estimated
#'     from the Jaccard similarity, \eqn{(2J / (1 + J))^{1/k}}, or from a
#'     containment \eqn{C}, \eqn{C^{1/k}}, as `sourmash compare --ani`
#'     estimates them (point estimates; 0 when no hashes are shared). Use
#'     containment ANI for isolates of different genome sizes or for
#'     incomplete genomes, and for an isolate against a metagenome.}
#' }
#'
#' All sketches must have the same `k`, `seed` and molecule, and one sketch
#' per sample (filter [smash_aggregate()]'s result first). Sketches at
#' different `scaled` values are downsampled to the largest, as sourmash
#' does. Hashes in common are counted with a sparse matrix, so thousands of
#' isolate sketches can be compared at once; large metagenome sketches are
#' slower, and benefit from `min_abundance` and `downsample` in
#' [smash_aggregate()].
#'
#' @param data A data frame from [smash_aggregate()], with one sketch per
#'   sample.
#' @param sample Column identifying the sample. Defaults to `"sample_id"`.
#' @param keep Columns of `data` describing the samples to carry into the
#'   result, each twice, with suffixes `_1` and `_2` (e.g.
#'   `host_subject_id_1`, `host_subject_id_2`). Defaults to `sample_type`,
#'   `species`, `sample_source`, and `host_subject_id` and
#'   `collection_date` where present.
#'
#' @return A tibble with one row per ordered pair of samples (both
#'   `sample_1`--`sample_2` and `sample_2`--`sample_1`, but not a sample with
#'   itself), with columns `sample_1`, `sample_2`, `n_hashes_1`,
#'   `n_hashes_2`, `n_shared`, the similarities above, and the `keep`
#'   columns. The sketch parameters are in its `"sketch"` attribute.
#' @seealso [smash_compare_plot()] to plot it, [smash_compare_matrix()] for
#'   a samples x samples matrix, and [smash_read_compare()] to read
#'   `sourmash compare` output instead.
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"),
#'                             k = 31, min_abundance = 2)
#' cmp <- smash_compare(sketches)
#' cmp
#'
#' # the most similar pairs of samples from different subjects
#' different <- cmp[cmp$host_subject_id_1 != cmp$host_subject_id_2, ]
#' head(different[order(-different$jaccard),
#'                c("sample_1", "sample_2", "jaccard", "angular_similarity")])
smash_compare <- function(data, sample = "sample_id", keep = NULL) {
  check_data(data)
  check_string(sample, "sample")
  check_cols(data, c(sample, "hashes", "k"))
  if (is.null(keep)) {
    keep <- intersect(c(target_cols, "host_subject_id", "collection_date"),
                      names(data))
  }
  if (!is.character(keep)) {
    stop("`keep` must be a character vector of column names.", call. = FALSE)
  }
  keep <- setdiff(keep, sample)
  check_cols(data, keep)
  data <- check_one_sketch(data, sample)
  n <- nrow(data)
  if (n < 2) stop("`data` must have at least two sketches.", call. = FALSE)
  if (any(lengths(data$hashes) == 0)) {
    warning("Some sketches have no hashes; their similarities are NA or 0.",
            call. = FALSE)
  }

  sim <- sketch_similarity(data$hashes, data$abundances)
  ids <- as.character(data[[sample]])
  k <- data$k[1]
  pairs <- which(row(sim$shared) != col(sim$shared), arr.ind = TRUE)
  i <- pairs[, 1]
  j <- pairs[, 2]
  size <- sim$size
  shared <- sim$shared[pairs]
  union <- size[i] + size[j] - shared
  out <- tibble::tibble(
    sample_1 = ids[i],
    sample_2 = ids[j],
    n_hashes_1 = size[i],
    n_hashes_2 = size[j],
    n_shared = shared,
    jaccard = ifelse(union > 0, shared / union, NA_real_),
    containment = ifelse(size[i] > 0, shared / size[i], NA_real_),
    max_containment = NA_real_,
    avg_containment = NA_real_,
    angular_similarity = if (is.null(sim$cosine)) NA_real_ else
      angular(sim$cosine[pairs])
  )
  rev_c <- ifelse(size[j] > 0, shared / size[j], NA_real_)
  out$max_containment <- pmax(out$containment, rev_c)
  out$avg_containment <- (out$containment + rev_c) / 2
  out$jaccard_ani <- jaccard_to_ani(out$jaccard, k)
  out$containment_ani <- containment_to_ani(out$containment, k)
  out$max_containment_ani <- containment_to_ani(out$max_containment, k)
  out$avg_containment_ani <- (out$containment_ani +
                                containment_to_ani(rev_c, k)) / 2
  for (col in keep) {
    out[[paste0(col, "_1")]] <- data[[col]][i]
    out[[paste0(col, "_2")]] <- data[[col]][j]
  }
  out <- out[order(match(out$sample_1, ids), match(out$sample_2, ids)), ]
  attr(out, "sketch") <- sketch_info(data)
  out
}

#' A samples x samples matrix of similarities
#'
#' Arranges one similarity from [smash_compare()] or [smash_read_compare()]
#' as a square matrix, laid out as `sourmash compare` lays it out, with 1 on
#' the diagonal. For the directional `containment` and `containment_ani`,
#' the value in row `a` and column `b` is the containment of `b` in `a` (the
#' fraction of `b`'s hashes found in `a`), as in `sourmash compare
#' --containment`.
#'
#' @param compare A tibble from [smash_compare()] or [smash_read_compare()].
#' @param metric The similarity to arrange, e.g. `"jaccard"`,
#'   `"containment"`, `"angular_similarity"` or `"max_containment_ani"`.
#' @param samples Optional order of the samples. Defaults to their order in
#'   `compare`.
#'
#' @return A numeric matrix with the samples as row and column names.
#' @seealso [smash_compare()].
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"), k = 31,
#'                             min_abundance = 2)
#' cmp <- smash_compare(sketches)
#' m <- smash_compare_matrix(cmp, "jaccard")
#' round(m[1:4, 1:4], 3)
#'
#' # hierarchical clustering on Jaccard distance
#' plot(hclust(as.dist(1 - m), method = "average"))
smash_compare_matrix <- function(compare, metric = "jaccard",
                                 samples = NULL) {
  check_data(compare, "compare")
  check_string(metric, "metric")
  check_cols(compare, c("sample_1", "sample_2", metric), "compare")
  ids <- samples %||% unique(c(compare$sample_1, compare$sample_2))
  m <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  diag(m) <- 1
  r <- match(compare$sample_2, ids)
  c <- match(compare$sample_1, ids)
  ok <- !is.na(r) & !is.na(c)
  m[cbind(r[ok], c[ok])] <- compare[[metric]][ok]
  # symmetric similarities also fill the mirror cell, so tables with each
  # pair only once give a full matrix
  if (!metric %in% directional_metrics) {
    m[cbind(c[ok], r[ok])] <- compare[[metric]][ok]
  }
  m
}

#' Read the output of `sourmash compare`
#'
#' Reads the CSV written by `sourmash compare --csv` into the same long
#' format as [smash_compare()], one row per ordered pair of samples, with
#' the similarity in a column named by `metric`. Use it to plot comparisons
#' made with sourmash (for example in the `smash_env` conda environment of
#' sra2lab; see `vignette("smash-compare")`) with [smash_compare_plot()].
#'
#' `sourmash compare --csv` writes a square matrix whose header holds the
#' signature names (for sra2lab sketches, the run accession or specimen ID).
#' With `data` (from [smash_aggregate()]), names are matched to its `name`
#' column to give each sample its `sample_id`, and the `keep` columns are
#' joined. For `--containment` matrices, the value in row `a` and column `b`
#' is the containment of `b` in `a`; it is read as the `containment` of
#' `sample_1` = `b` in `sample_2` = `a`, as in [smash_compare()].
#'
#' @param file Path of the CSV written by `sourmash compare --csv`.
#' @param metric What the matrix holds, to name the value column:
#'   `"jaccard"` (`sourmash compare --ignore-abundance`),
#'   `"angular_similarity"` (the default output for sketches with
#'   abundances), `"containment"` (`--containment`), `"max_containment"`,
#'   `"avg_containment"`, or with `--ani`, `"jaccard_ani"`,
#'   `"containment_ani"`, `"max_containment_ani"` or
#'   `"avg_containment_ani"`. Distance matrices (`--distance-matrix`) are
#'   converted back to similarities with `distance = TRUE`.
#' @param distance If `TRUE`, the file is a distance matrix
#'   (`--distance-matrix`), and its values are converted to similarities
#'   (1 - distance).
#' @param data Optional data frame from [smash_aggregate()], to match
#'   signature names to samples and join `keep` columns.
#' @inheritParams smash_compare
#'
#' @return A tibble with one row per ordered pair of samples: `sample_1`,
#'   `sample_2`, the `metric` column, and the `keep` columns when `data` is
#'   given.
#' @seealso [smash_compare()], which computes the same in R.
#' @export
#' @examples
#' \dontrun{
#' # in a shell, or with system2() from R (see vignette("smash-compare")):
#' # sourmash compare -k 31 --ignore-abundance --csv data/compare_k31.csv \
#' #   data/smash/*_k31_scale1000_seed42_abund.sig
#' sketches <- smash_aggregate("data/smash", metadata = "data/runs.csv",
#'                             k = 31)
#' cmp <- smash_read_compare("data/compare_k31.csv", metric = "jaccard",
#'                           data = sketches)
#' smash_compare_plot(cmp, "jaccard", type = "distribution",
#'                    subject = "host_subject_id")
#' }
smash_read_compare <- function(file, metric = "jaccard", distance = FALSE,
                               data = NULL, sample = "sample_id",
                               keep = NULL) {
  check_string(file, "file")
  check_string(metric, "metric")
  check_flag(distance, "distance")
  if (!file.exists(file)) stop("File not found: ", file, call. = FALSE)
  tab <- utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
  labels <- names(tab)
  m <- as.matrix(tab)
  if (nrow(m) != ncol(m) || !is.numeric(m)) {
    stop(basename(file), " is not a square numeric matrix from `sourmash ",
         "compare --csv`.", call. = FALSE)
  }
  if (distance) m <- 1 - m
  ids <- labels
  if (!is.null(data)) {
    check_data(data)
    check_cols(data, c(sample, "name"))
    data <- check_one_sketch(data, sample, downsample = FALSE)
    found <- match(labels, data$name)
    found[is.na(found)] <- match(labels[is.na(found)],
                                 as.character(data[[sample]]))
    if (anyNA(found)) {
      warning(sum(is.na(found)), " signature name(s) in ", basename(file),
              " match no sample in `data`: ",
              paste(utils::head(labels[is.na(found)], 5), collapse = ", "),
              call. = FALSE)
    }
    ids <- ifelse(is.na(found), labels, as.character(data[[sample]])[found])
  }
  pairs <- which(row(m) != col(m), arr.ind = TRUE)
  # row a, column b: for containment, b contained in a
  out <- tibble::tibble(sample_1 = ids[pairs[, 2]],
                        sample_2 = ids[pairs[, 1]])
  out[[metric]] <- m[pairs]
  out <- out[order(match(out$sample_1, ids), match(out$sample_2, ids)), ]
  if (!is.null(data)) {
    if (is.null(keep)) {
      keep <- intersect(c(target_cols, "host_subject_id", "collection_date"),
                        names(data))
    }
    keep <- setdiff(keep, sample)
    check_cols(data, keep)
    rows1 <- match(out$sample_1, as.character(data[[sample]]))
    rows2 <- match(out$sample_2, as.character(data[[sample]]))
    for (col in keep) {
      out[[paste0(col, "_1")]] <- data[[col]][rows1]
      out[[paste0(col, "_2")]] <- data[[col]][rows2]
    }
    attr(out, "sketch") <- sketch_info(data)
  }
  out
}

# Internal helpers ---------------------------------------------------------

directional_metrics <- c("containment", "containment_ani")

compare_metrics <- c("jaccard", "containment", "max_containment",
                     "avg_containment", "angular_similarity", "jaccard_ani",
                     "containment_ani", "max_containment_ani",
                     "avg_containment_ani")

# One sketch per sample, all at one k, seed and molecule; sketches at
# several scaled values are downsampled to the largest.
check_one_sketch <- function(data, sample, downsample = TRUE) {
  ids <- as.character(data[[sample]])
  if (anyNA(ids)) stop("Some samples have no `", sample, "`.", call. = FALSE)
  if (anyDuplicated(ids)) {
    dup <- ids[duplicated(ids)][1]
    stop("Some samples have more than one sketch (e.g. ", dup, "); keep ",
         "one per sample first, e.g. smash_aggregate(..., k = 31, ",
         "method = \"abund\").", call. = FALSE)
  }
  for (col in intersect(c("k", "seed", "molecule"), names(data))) {
    v <- unique(data[[col]])
    if (length(v) > 1) {
      stop("The sketches have more than one `", col, "` (",
           paste(v, collapse = ", "), "); compare sketches with the same ",
           col, " only.", call. = FALSE)
    }
  }
  if (downsample && "scaled" %in% names(data) &&
      length(unique(data$scaled)) > 1) {
    target <- max(data$scaled)
    message("Sketches at different `scaled` values were downsampled to ",
            "scaled = ", target, ".")
    data <- downsample_sketches(data, target)
  }
  data
}

# Pairwise shared-hash counts (and abundance cosines) of a list of hash
# vectors, via a sparse hashes x sketches matrix.
sketch_similarity <- function(hashes, abundances = NULL) {
  n <- length(hashes)
  len <- lengths(hashes)
  universe <- unique(unlist(hashes, use.names = FALSE))
  rows <- match(unlist(hashes, use.names = FALSE), universe)
  cols <- rep(seq_len(n), len)
  presence <- Matrix::sparseMatrix(i = rows, j = cols, x = 1,
                                   dims = c(length(universe), n))
  shared <- as.matrix(Matrix::crossprod(presence))
  out <- list(shared = shared, size = len, cosine = NULL)
  has_abund <- !is.null(abundances) &&
    all(!vapply(abundances, is.null, logical(1)))
  if (has_abund) {
    w <- Matrix::sparseMatrix(
      i = rows, j = cols,
      x = as.numeric(unlist(abundances, use.names = FALSE)),
      dims = c(length(universe), n)
    )
    dots <- as.matrix(Matrix::crossprod(w))
    norms <- sqrt(diag(dots))
    out$cosine <- dots / outer(norms, norms)
  }
  out
}

angular <- function(cosine) {
  1 - 2 * acos(pmin(pmax(cosine, -1), 1)) / pi
}

jaccard_to_ani <- function(j, k) {
  ifelse(is.na(j), NA_real_, ifelse(j > 0, (2 * j / (1 + j))^(1 / k), 0))
}

containment_to_ani <- function(c, k) {
  ifelse(is.na(c), NA_real_, ifelse(c > 0, c^(1 / k), 0))
}

sketch_info <- function(data) {
  cols <- intersect(c("k", "scaled", "seed", "method", "molecule"),
                    names(data))
  as.list(unique(data[cols])[1, ])
}
