#' Plot a heatmap of hashes across subjects, sources and time
#'
#' Draws a hashes x samples heatmap with [ggplot2::geom_tile()]: one row per
#' hash (a hashed k-mer kept in the sketches), one column per sample, with
#' the columns split into panels by subject, ordered by time within each
#' subject, and labelled by date and source. A hash seen in several of a
#' subject's samples, or in several subjects, shows k-mers (and so, at
#' k = 31 or 51, genomes) that persist or are shared.
#'
#' A sketch holds thousands to millions of hashes, so only `top_n` are
#' shown, chosen in one of three ways:
#' \describe{
#'   \item{`hashes`}{hashes you choose: a vector of hashes, or a data frame
#'     with a `hash` column and optionally a `group` column (e.g. the strain
#'     or species each hash was assigned to), which splits the rows into
#'     panels. For example, the hashes private to one subject from
#'     [smash_hashes()], or those of an isolate's genome.}
#'   \item{`reference`}{the hashes of one or more reference samples, e.g. an
#'     isolate, to see which other samples (e.g. metagenomes) hold them.}
#'   \item{otherwise}{hashes ranked by `select`: `"shared"` (the default)
#'     ranks hashes found in at least two samples but not in all by the
#'     number of samples they are in, `"prevalent"` ranks all hashes by the
#'     number of samples they are in, and `"abundant"` by their mean
#'     abundance across samples (sketches with abundances only).}
#' }
#' Ties are broken by mean abundance, then by hash. With `reference`, hashes
#' are ranked by the number of *other* samples they are in.
#'
#' `value` sets what the tiles show: `"presence"` (the default; hashes absent
#' from a sample are grey), `"abundance"` (the k-mer count of the hash in the
#' sample's sketch) or `"log10"` (its log10).
#'
#' @param data A data frame from [smash_aggregate()], with one sketch per
#'   sample.
#' @param sample Column identifying the sample. Defaults to `"sample_id"`.
#' @param subject Optional column identifying the subject; samples are split
#'   into side-by-side panels by subject.
#' @param time Optional column giving each sample's time (a `Date`, date
#'   text, or number), to order the samples within each subject and label
#'   them.
#' @param site Optional column with the sample's source or site (e.g.
#'   `"sample_source"`), added to the sample labels.
#' @param sample_label Optional column to label the samples with, instead of
#'   their `time` and `site` (or, without these, their `sample`). It must
#'   have one value per sample.
#' @param hashes Optional hashes to show: a character vector, or a data frame
#'   with columns `hash` and (optionally) `group`. See Details.
#' @param reference Optional sample(s) whose hashes are shown. See Details.
#' @param top_n Number of hashes to show. `Inf` shows all (which can be
#'   slow to draw).
#' @param select How to rank hashes when neither `hashes` nor `reference` is
#'   given: `"shared"`, `"prevalent"` or `"abundant"`. See Details.
#' @param value `"presence"`, `"abundance"` or `"log10"`.
#' @param min_abundance Drop hashes seen fewer than this many times, in
#'   sketches with abundances, before choosing and plotting. Defaults to 1.
#' @param cluster Order hashes and/or samples by hierarchical clustering
#'   ([stats::hclust()], on Jaccard distances of presence for `value =
#'   "presence"`, otherwise on Euclidean distances of the plotted values):
#'   `"hashes"` (the default), `"none"`, `"samples"` or `"both"`. Samples
#'   are clustered within each subject; unclustered samples are ordered by
#'   `time`.
#' @param show_hash_labels Show the hashes as row labels? Defaults to `TRUE`
#'   when 60 or fewer hashes are shown.
#' @param palette A viridis palette option for the fill scale.
#'
#' @return A ggplot object. The plotted values are in its `data` element,
#'   with columns `sample`, `hash`, `abundance`, `value` and the sample
#'   columns.
#' @seealso [smash_aggregate()] to make `data`, [smash_hashes()] to choose
#'   hashes, and [smash_compare_plot()] to compare whole sketches.
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"), k = 51)
#'
#' smash_heatmap(sketches, subject = "host_subject_id",
#'               time = "collection_date", site = "sample_source")
#'
#' # k-mer abundances of the most prevalent hashes
#' smash_heatmap(sketches, subject = "host_subject_id",
#'               time = "collection_date", site = "sample_source",
#'               select = "prevalent", value = "log10")
#'
#' # where are the hashes of one stool sample found?
#' smash_heatmap(sketches, subject = "host_subject_id",
#'               time = "collection_date", site = "sample_source",
#'               reference = "SRR41520874", top_n = 40)
smash_heatmap <- function(data, sample = "sample_id", subject = NULL,
                          time = NULL, site = NULL, sample_label = NULL,
                          hashes = NULL, reference = NULL, top_n = 50,
                          select = c("shared", "prevalent", "abundant"),
                          value = c("presence", "abundance", "log10"),
                          min_abundance = 1,
                          cluster = c("hashes", "none", "samples", "both"),
                          show_hash_labels = NULL, palette = "viridis") {
  check_data(data)
  check_string(sample, "sample")
  for (arg in c("subject", "time", "site", "sample_label")) {
    check_string(get(arg), arg, null_ok = TRUE)
  }
  check_cols(data, list(sample, subject, time, site, sample_label, "hashes"))
  select <- match.arg(select)
  value <- match.arg(value)
  cluster <- match.arg(cluster)
  if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n < 1) {
    stop("`top_n` must be a positive number.", call. = FALSE)
  }
  check_number(min_abundance, "min_abundance", min = 1)
  if (!is.null(show_hash_labels)) {
    check_flag(show_hash_labels, "show_hash_labels")
  }
  data <- check_one_sketch(data, sample)
  if (min_abundance > 1) data <- filter_abundance(data, min_abundance)
  has_abund <- "abundances" %in% names(data) &&
    all(!vapply(data$abundances, is.null, logical(1)))
  if (value != "presence" && !has_abund) {
    stop("`value = \"", value, "\"` needs sketches with abundances; use ",
         "`value = \"presence\"`.", call. = FALSE)
  }
  if (select == "abundant" && !has_abund && is.null(hashes) &&
      is.null(reference)) {
    stop("`select = \"abundant\"` needs sketches with abundances.",
         call. = FALSE)
  }

  ids <- as.character(data[[sample]])
  long <- tibble::tibble(
    sample = rep(ids, lengths(data$hashes)),
    hash = unlist(data$hashes, use.names = FALSE),
    abundance = if (has_abund)
      as.numeric(unlist(data$abundances, use.names = FALSE)) else 1
  )

  # which hashes
  groups <- NULL
  if (!is.null(hashes)) {
    if (!is.null(reference)) {
      warning("`reference` is ignored when `hashes` is given.", call. = FALSE)
    }
    if (is.data.frame(hashes)) {
      check_cols(hashes, "hash", "hashes")
      wanted <- as.character(hashes$hash)
      if ("group" %in% names(hashes)) {
        groups <- dplyr::distinct(tibble::tibble(
          hash = wanted, group = as.character(hashes$group)
        ))
        if (anyDuplicated(groups$hash)) {
          stop("Each hash in `hashes` must have one `group`.", call. = FALSE)
        }
      }
    } else {
      wanted <- as.character(hashes)
    }
    wanted <- unique(wanted[!is.na(wanted)])
    others <- ids
  } else if (!is.null(reference)) {
    reference <- as.character(reference)
    if (!all(reference %in% ids)) {
      stop("`reference` sample(s) not found in `data`: ",
           paste(setdiff(reference, ids), collapse = ", "), call. = FALSE)
    }
    wanted <- unique(long$hash[long$sample %in% reference])
    others <- setdiff(ids, reference)
  } else {
    wanted <- NULL
    others <- ids
  }
  cand <- if (is.null(wanted)) long else long[long$hash %in% wanted, ]
  if (nrow(cand) == 0) {
    stop("None of the chosen hashes are in the sketches.", call. = FALSE)
  }
  rank <- dplyr::summarise(
    cand,
    prevalence = sum(.data$sample %in% others),
    mean_abundance = sum(.data$abundance) / length(ids),
    .by = "hash"
  )
  if (is.null(wanted) && select == "shared") {
    rank <- rank[rank$prevalence >= 2 & rank$prevalence < length(ids), ]
    if (nrow(rank) == 0) {
      stop("No hash is shared by some but not all samples; try `select = ",
           "\"prevalent\"`.", call. = FALSE)
    }
  }
  ord <- if (is.null(wanted) && select == "abundant") {
    order(-rank$mean_abundance, -rank$prevalence, pad_hash(rank$hash))
  } else {
    order(-rank$prevalence, -rank$mean_abundance, pad_hash(rank$hash))
  }
  chosen <- utils::head(rank$hash[ord], min(top_n, nrow(rank)))
  if (!is.null(wanted) && length(wanted) > length(chosen)) {
    missing <- length(setdiff(wanted, long$hash))
    if (missing > 0) {
      message(missing, " of the chosen hashes are in none of the sketches.")
    }
  }

  m <- long_to_matrix(long[long$hash %in% chosen, ], "sample", "hash",
                      "abundance")
  m <- m[intersect(ids, rownames(m)), , drop = FALSE]
  absent_rows <- setdiff(ids, rownames(m))
  if (length(absent_rows) > 0) {
    m <- rbind(m, matrix(0, length(absent_rows), ncol(m),
                         dimnames = list(absent_rows, colnames(m))))
  }
  m <- m[ids, chosen, drop = FALSE]
  values <- switch(value,
    presence = replace(m * 0 + 1, m <= 0, NA),
    abundance = replace(m, m <= 0, NA),
    log10 = replace(log10(m), m <= 0, NA)
  )

  # samples: info, order and labels
  info <- tibble::tibble(sample = ids)
  if (!is.null(subject)) info$subject <- as.character(data[[subject]])
  if (!is.null(time)) {
    t <- data[[time]]
    info$time <- if (is.numeric(t)) t else as_date(t)
  }
  if (!is.null(site)) info$site <- as.character(data[[site]])
  info$label <- if (!is.null(sample_label)) {
    as.character(data[[sample_label]])
  } else if (!is.null(time) || !is.null(site)) {
    trimws(paste(if (!is.null(time)) format(info$time) else "",
                 if (!is.null(site)) info$site else "",
                 sep = if (!is.null(time) && !is.null(site)) " \u00b7 " else
                   ""))
  } else {
    ids
  }
  default_order <- order(
    if (is.null(subject)) rep("", nrow(info)) else info$subject,
    if (is.null(time)) rep(0, nrow(info)) else info$time,
    if (is.null(site)) rep("", nrow(info)) else info$site,
    info$sample
  )

  presence <- !is.na(values)
  cluster_dist <- function(x, pres) {
    if (value == "presence") {
      stats::dist(pres * 1, method = "binary")
    } else {
      filled <- x
      filled[is.na(filled)] <- min(x, na.rm = TRUE) - 1
      stats::dist(filled)
    }
  }
  hash_order <- chosen
  if (cluster %in% c("hashes", "both") && ncol(m) > 2) {
    dd <- cluster_dist(t(values), t(presence))
    dd[is.na(dd)] <- 1
    hash_order <- chosen[stats::hclust(dd, method = "average")$order]
  }
  sample_order <- ids[default_order]
  if (cluster %in% c("samples", "both")) {
    grp <- if (is.null(subject)) rep("all", length(ids)) else info$subject
    grp <- grp[match(sample_order, ids)]
    sample_order <- unlist(lapply(split(sample_order, factor(grp,
      levels = unique(grp))), function(s) {
      if (length(s) > 2) {
        dd <- cluster_dist(values[s, , drop = FALSE],
                           presence[s, , drop = FALSE])
        dd[is.na(dd)] <- 1
        s[stats::hclust(dd, method = "average")$order]
      } else {
        s
      }
    }), use.names = FALSE)
  }

  plot_data <- tibble::tibble(
    sample = rep(rownames(m), times = ncol(m)),
    hash = rep(colnames(m), each = nrow(m)),
    abundance = as.vector(m),
    value = as.vector(values)
  )
  plot_data <- dplyr::left_join(plot_data, info, by = "sample")
  if (!is.null(groups)) {
    plot_data <- dplyr::left_join(plot_data, groups, by = "hash")
    plot_data$group[is.na(plot_data$group)] <- "(no group)"
  }
  plot_data$hash <- factor(plot_data$hash, levels = rev(hash_order))
  plot_data$sample <- factor(plot_data$sample, levels = sample_order)
  if (value == "presence") {
    plot_data$value <- factor(ifelse(is.na(plot_data$value), NA, "Present"))
  }

  show_labels <- show_hash_labels %||% (length(chosen) <= 60)
  fill_scale <- if (value == "presence") {
    ggplot2::scale_fill_manual(
      values = c(Present = scales_viridis(3, palette)[2]),
      breaks = "Present", na.value = "grey92", name = NULL
    )
  } else {
    ggplot2::scale_fill_viridis_c(
      option = palette, na.value = "grey92",
      name = if (value == "log10") "log10 k-mer\nabundance" else
        "k-mer\nabundance"
    )
  }
  x_labels <- stats::setNames(info$label, info$sample)
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$sample,
                                               y = .data$hash,
                                               fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    fill_scale +
    ggplot2::scale_x_discrete(labels = x_labels, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(
      x = NULL,
      y = paste0("Hash (", length(chosen), " shown",
                 if ("k" %in% names(data)) paste0(", k = ", data$k[1]),
                 ")")
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                          colour = "black"),
      axis.text.y = if (show_labels)
        ggplot2::element_text(colour = "black", family = "mono", size = 7)
      else ggplot2::element_blank(),
      axis.ticks.y = if (show_labels) ggplot2::element_line() else
        ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "white"),
      legend.position = "right"
    )
  if (!is.null(subject) || !is.null(groups)) {
    p <- p + ggplot2::facet_grid(
      rows = if (!is.null(groups)) ggplot2::vars(.data$group),
      cols = if (!is.null(subject)) ggplot2::vars(.data$subject),
      scales = "free", space = "free",
      labeller = ggplot2::label_wrap_gen(width = 10)
    )
    # a panel of one or two samples is too narrow for a subject label
    if (!is.null(subject)) {
      per_subject <- tapply(p$data$sample, p$data$subject,
                            function(x) length(unique(x)))
      longest <- max(nchar(names(per_subject)))
      if (any(per_subject * 4 < longest)) {
        p <- p + ggplot2::theme(
          strip.text.x = ggplot2::element_text(angle = 90)
        )
      }
    }
  }
  p
}
