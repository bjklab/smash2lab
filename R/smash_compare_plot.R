#' Plot pairwise comparisons of sketches
#'
#' Plots one similarity from [smash_compare()] (or [smash_read_compare()])
#' in one of four ways:
#' \describe{
#'   \item{`"matrix"`}{a samples x samples tile plot of the similarity. With
#'     `subject`, samples are grouped into blocks by subject (and ordered by
#'     `time` within them), so pairs from the same subject sit on the
#'     diagonal blocks.}
#'   \item{`"distribution"`}{histograms of the similarity over pairs of
#'     samples, split by whether the two samples are from the same subject
#'     (with `subject`) and, with `group`, in one panel per group, using
#'     only pairs of samples from the same group (e.g. isolates of the same
#'     species, or metagenomes from the same source).}
#'   \item{`"ordination"`}{a principal coordinates analysis (PCoA,
#'     [stats::cmdscale()]) of the distances 1 - similarity, with points
#'     coloured by `color` (by default `subject`) and shaped by `shape`. With
#'     `group`, a separate ordination for each group, in its own panel.}
#'   \item{`"network"`}{samples as points (placed by the PCoA, or in a circle
#'     with `layout = "circle"`), joined where the similarity is at least
#'     `threshold`: candidate shared strains or transmission events. For the
#'     directional `containment` and `containment_ani`, arrows point from
#'     `sample_1` to the sample it is contained in, `sample_2`.}
#' }
#'
#' **Which similarity?** For isolates, Jaccard similarity or its ANI
#' estimate compares whole genomes, while containment ANI (`max_containment_ani`
#' for a symmetric value) is robust to differences in genome size and
#' mobile elements; same-strain isolates typically have ANI of at least 0.995
#' (0.999 for recent transmission), best resolved at k = 51 and a small
#' `scaled`. For metagenomes, angular similarity (with abundances) or
#' Jaccard similarity compare whole communities, and the containment of an
#' isolate in a metagenome shows whether the metagenome holds its genome.
#'
#' @param compare A tibble from [smash_compare()] or [smash_read_compare()].
#' @param metric The similarity to plot, a column of `compare`: e.g.
#'   `"jaccard"` (the default), `"angular_similarity"`, `"containment"`,
#'   `"max_containment"` or one of the ANI estimates such as
#'   `"max_containment_ani"`. The ordination needs a symmetric similarity
#'   (not `"containment"` or `"containment_ani"`).
#' @param type `"matrix"`, `"distribution"`, `"ordination"` or `"network"`.
#' @param subject Optional sample column (as named in [smash_compare()]'s
#'   `keep`, without the `_1` or `_2`) identifying the subject, e.g.
#'   `"host_subject_id"`.
#' @param group Optional sample column to split the distribution and
#'   ordination into panels, e.g. `"species"` (isolates) or
#'   `"sample_source"`.
#' @param time Optional sample column (a date or number) to order samples
#'   within subjects in the matrix.
#' @param color,shape Optional sample columns for point colour and shape in
#'   the ordination and network. `color` defaults to `subject`, and `shape`
#'   to `"sample_type"` when the samples include both isolates and
#'   metagenomes.
#' @param threshold For the network, the similarity at or above which two
#'   samples are joined; also drawn as a dashed line on the distribution.
#'   Defaults to 0.995 for ANI estimates, and the 95th percentile of the
#'   similarity otherwise.
#' @param sample_label Optional sample column to label the samples with, in
#'   the matrix and network. Defaults to the sample IDs in the matrix, and
#'   no labels in the network.
#' @param layout For the network: `"pcoa"` (the default) or `"circle"`.
#' @param palette A viridis palette option.
#'
#' @return A ggplot object. The plotted values are in its `data` element.
#' @seealso [smash_compare()] for the similarities, and
#'   [smash_compare_matrix()] for them as a matrix.
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"),
#'                             k = 31, min_abundance = 2)
#' cmp <- smash_compare(sketches)
#'
#' smash_compare_plot(cmp, "jaccard", subject = "host_subject_id",
#'                    time = "collection_date")
#'
#' smash_compare_plot(cmp, "angular_similarity", type = "distribution",
#'                    subject = "host_subject_id", group = "sample_source")
#'
#' smash_compare_plot(cmp, "angular_similarity", type = "ordination",
#'                    subject = "host_subject_id", shape = "sample_source")
#'
#' smash_compare_plot(cmp, "jaccard", type = "network",
#'                    subject = "host_subject_id", shape = "sample_source")
smash_compare_plot <- function(compare, metric = "jaccard",
                               type = c("matrix", "distribution",
                                        "ordination", "network"),
                               subject = NULL, group = NULL, time = NULL,
                               color = subject, shape = NULL,
                               threshold = NULL, sample_label = NULL,
                               layout = c("pcoa", "circle"),
                               palette = "turbo") {
  check_data(compare, "compare")
  check_string(metric, "metric")
  type <- match.arg(type)
  layout <- match.arg(layout)
  for (arg in c("subject", "group", "time", "color", "shape",
                "sample_label")) {
    check_string(get(arg), arg, null_ok = TRUE)
  }
  check_cols(compare, c("sample_1", "sample_2", metric), "compare")
  # the sample IDs themselves are `sample_1` and `sample_2`
  as_sample <- function(v) {
    if (!is.null(v) && !paste0(v, "_1") %in% names(compare) &&
        v %in% c("sample_id", "sample")) "sample" else v
  }
  sample_label <- as_sample(sample_label)
  color <- as_sample(color)
  vars <- setdiff(unique(c(subject, group, time, color, shape,
                           sample_label)), "sample")
  for (v in vars) {
    if (!all(paste0(v, c("_1", "_2")) %in% names(compare))) {
      stop("Columns `", v, "_1` and `", v, "_2` not found in `compare`; ",
           "carry `", v, "` into it with `keep` in smash_compare().",
           call. = FALSE)
    }
  }
  if (is.null(shape) && "sample_type_1" %in% names(compare) &&
      length(unique(stats::na.omit(c(compare$sample_type_1,
                                     compare$sample_type_2)))) > 1) {
    shape <- "sample_type"
  }
  if (!is.null(threshold)) check_number(threshold, "threshold")
  if (is.null(threshold) && type %in% c("distribution", "network")) {
    threshold <- if (grepl("_ani$", metric)) 0.995 else
      unname(stats::quantile(compare[[metric]], 0.95, na.rm = TRUE))
    if (type == "network") {
      message("Joining samples with ", metric, " >= ",
              signif(threshold, 3), " (set `threshold` to change).")
    }
  }

  info <- sample_info(compare, unique(c(vars, shape)))
  cmp <- tibble::tibble(sample_1 = as.character(compare$sample_1),
                        sample_2 = as.character(compare$sample_2),
                        value = as.numeric(compare[[metric]]))
  label <- metric_label(metric)

  switch(type,
    matrix = compare_matrix_plot(cmp, info, label, subject, time,
                                 sample_label, palette),
    distribution = compare_distribution_plot(cmp, info, label, metric,
                                             subject, group, threshold,
                                             palette),
    ordination = compare_ordination_plot(cmp, info, label, metric, group,
                                         color, shape, palette),
    network = compare_network_plot(cmp, info, label, metric, color, shape,
                                   threshold, sample_label, layout, palette)
  )
}

# Internal helpers ---------------------------------------------------------

# One row per sample, with the columns `vars` (from their _1/_2 copies).
sample_info <- function(compare, vars) {
  one <- function(suffix) {
    out <- tibble::tibble(sample = as.character(compare[[paste0("sample",
                                                                suffix)]]))
    for (v in vars) out[[v]] <- compare[[paste0(v, suffix)]]
    out
  }
  info <- dplyr::distinct(dplyr::bind_rows(one("_1"), one("_2")))
  if (anyDuplicated(info$sample)) {
    stop("Sample columns must have one value per sample.", call. = FALSE)
  }
  info
}

metric_label <- function(metric) {
  switch(metric,
    jaccard = "Jaccard similarity",
    containment = "Containment",
    max_containment = "Maximum containment",
    avg_containment = "Average containment",
    angular_similarity = "Angular similarity",
    jaccard_ani = "ANI (from Jaccard)",
    containment_ani = "ANI (from containment)",
    max_containment_ani = "ANI (from maximum containment)",
    avg_containment_ani = "ANI (from average containment)",
    pretty_name(metric)
  )
}

compare_theme <- function() {
  ggplot2::theme_bw() +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "white"),
      axis.text = ggplot2::element_text(colour = "black"),
      legend.position = "bottom",
      legend.box = "vertical",
      plot.title.position = "plot"
    )
}

compare_matrix_plot <- function(cmp, info, label, subject, time,
                                sample_label, palette) {
  diag_rows <- tibble::tibble(sample_1 = info$sample, sample_2 = info$sample,
                              value = NA_real_)
  d <- dplyr::bind_rows(cmp, diag_rows)
  ord <- order(
    if (is.null(subject)) rep("", nrow(info)) else
      as.character(info[[subject]]),
    if (is.null(time)) rep(0, nrow(info)) else {
      t <- info[[time]]
      if (is.numeric(t)) t else as.numeric(as_date(t))
    },
    info$sample
  )
  levels <- info$sample[ord]
  d$sample_1 <- factor(d$sample_1, levels = levels)
  d$sample_2 <- factor(d$sample_2, levels = rev(levels))
  if (!is.null(subject)) {
    subj <- stats::setNames(as.character(info[[subject]]), info$sample)
    d$subject_1 <- subj[as.character(d$sample_1)]
    d$subject_2 <- subj[as.character(d$sample_2)]
  }
  labels <- if (is.null(sample_label)) ggplot2::waiver() else
    stats::setNames(as.character(info[[sample_label]]), info$sample)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$sample_1,
                                       y = .data$sample_2,
                                       fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_viridis_c(option = if (palette == "turbo")
      "viridis" else palette, na.value = "grey30", name = label) +
    ggplot2::scale_x_discrete(labels = labels, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = labels, expand = c(0, 0)) +
    ggplot2::labs(x = "Sample 1", y = "Sample 2") +
    compare_theme() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1,
                                          vjust = 0.5),
      legend.position = "right",
      panel.spacing = ggplot2::unit(1, "pt")
    )
  if (!is.null(subject)) {
    p <- p + ggplot2::facet_grid(
      rows = ggplot2::vars(.data$subject_2),
      cols = ggplot2::vars(.data$subject_1),
      scales = "free", space = "free", switch = "both"
    ) +
      ggplot2::theme(strip.placement = "outside",
                     strip.text.y.left = ggplot2::element_text(angle = 0),
                     strip.text.x = ggplot2::element_text(angle = 90))
  }
  p
}

compare_distribution_plot <- function(cmp, info, label, metric, subject,
                                      group, threshold, palette) {
  d <- cmp
  # one row per unordered pair for symmetric similarities
  if (!metric %in% directional_metrics) d <- d[d$sample_1 < d$sample_2, ]
  get <- function(s, v) info[[v]][match(s, info$sample)]
  if (!is.null(group)) {
    g1 <- get(d$sample_1, group)
    g2 <- get(d$sample_2, group)
    keep <- !is.na(g1) & !is.na(g2) & g1 == g2
    d <- d[keep, ]
    d$group <- as.character(g1[keep])
    if (nrow(d) == 0) {
      stop("No pairs of samples from the same `group`.", call. = FALSE)
    }
  }
  if (!is.null(subject)) {
    s1 <- get(d$sample_1, subject)
    s2 <- get(d$sample_2, subject)
    d$pair <- factor(ifelse(!is.na(s1) & !is.na(s2) & s1 == s2,
                            "Same subject", "Different subjects"),
                     levels = c("Same subject", "Different subjects"))
  } else {
    d$pair <- factor("All pairs")
  }
  d <- d[!is.na(d$value), ]
  medians <- dplyr::summarise(d, median = stats::median(.data$value),
                              n = dplyr::n(),
                              .by = c(if (!is.null(group)) "group", "pair"))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$value, fill = .data$pair)) +
    ggplot2::geom_histogram(bins = 30, colour = "black", linewidth = 0.2,
                            alpha = 0.7, position = "identity") +
    ggplot2::geom_vline(data = medians,
                        ggplot2::aes(xintercept = .data$median,
                                     colour = .data$pair),
                        linewidth = 0.8, show.legend = FALSE) +
    ggplot2::scale_fill_viridis_d(option = palette, begin = 0.15, end = 0.85,
                                  name = NULL, drop = FALSE) +
    ggplot2::scale_colour_viridis_d(option = palette, begin = 0.15,
                                    end = 0.85, drop = FALSE) +
    ggplot2::labs(x = label, y = "Pairs of samples") +
    compare_theme()
  if (!is.null(threshold)) {
    p <- p + ggplot2::geom_vline(xintercept = threshold, linetype = "dashed",
                                 colour = "grey40")
  }
  if (!is.null(group)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$group), scales = "free_y",
                                 ncol = 1, strip.position = "top")
  }
  p
}

# PCoA coordinates (first two axes) of samples from 1 - similarity.
pcoa_coords <- function(cmp, samples) {
  m <- matrix(NA_real_, length(samples), length(samples),
              dimnames = list(samples, samples))
  diag(m) <- 0
  keep <- cmp$sample_1 %in% samples & cmp$sample_2 %in% samples
  m[cbind(cmp$sample_1[keep], cmp$sample_2[keep])] <- 1 - cmp$value[keep]
  m[is.na(m)] <- t(m)[is.na(m)]
  m[is.na(m)] <- 1
  m <- (m + t(m)) / 2
  if (length(samples) < 3) {
    return(tibble::tibble(sample = samples, axis_1 = c(-0.5, 0.5)[
      seq_along(samples)] * m[1, length(samples)], axis_2 = 0,
      var_1 = NA_real_, var_2 = NA_real_))
  }
  fit <- stats::cmdscale(stats::as.dist(m), k = 2, eig = TRUE)
  pos <- fit$eig[fit$eig > 0]
  var <- fit$eig[1:2] / sum(pos)
  pts <- fit$points
  if (ncol(pts) < 2) pts <- cbind(pts, 0)
  tibble::tibble(sample = samples, axis_1 = pts[, 1], axis_2 = pts[, 2],
                 var_1 = var[1], var_2 = var[2])
}

# Points filled by `color` and shaped by `shape` (filled shapes 21-25).
point_geom <- function(color, shape, size) {
  mapping <- if (!is.null(color) && !is.null(shape)) {
    ggplot2::aes(fill = .data[[color]], shape = .data[[shape]])
  } else if (!is.null(color)) {
    ggplot2::aes(fill = .data[[color]])
  } else if (!is.null(shape)) {
    ggplot2::aes(shape = .data[[shape]])
  } else {
    ggplot2::aes()
  }
  args <- list(mapping = mapping, size = size, colour = "black")
  if (is.null(shape)) args$shape <- 21
  if (is.null(color)) args$fill <- "grey60"
  do.call(ggplot2::geom_point, args)
}

point_layers <- function(color, shape, palette, info_colour,
                         n_shapes = 0) {
  fill_scale <- if (is.null(color)) NULL else if (is.numeric(info_colour)) {
    ggplot2::scale_fill_viridis_c(option = palette, name = pretty_name(color))
  } else {
    ggplot2::scale_fill_viridis_d(option = palette, name = pretty_name(color),
                                  na.value = "grey60")
  }
  shape_scale <- if (is.null(shape)) NULL else
    ggplot2::scale_shape_manual(values = c(21, 24, 22, 23, 25, 21, 24, 22),
                                name = pretty_name(shape))
  # long legends wrap onto rows of three keys
  rows <- function(n) if (n > 4) ceiling(n / 3)
  list(fill_scale, shape_scale,
       if (!is.null(color) && !is.numeric(info_colour)) ggplot2::guides(
         fill = ggplot2::guide_legend(
           override.aes = list(shape = 21),
           nrow = rows(length(unique(info_colour)))
         )
       ),
       if (!is.null(shape)) ggplot2::guides(
         shape = ggplot2::guide_legend(nrow = rows(n_shapes))
       ))
}

compare_ordination_plot <- function(cmp, info, label, metric, group, color,
                                    shape, palette) {
  if (metric %in% directional_metrics) {
    stop("The ordination needs a symmetric similarity; use e.g. ",
         "\"max_containment\" or \"max_containment_ani\" rather than \"",
         metric, "\".", call. = FALSE)
  }
  groups <- if (is.null(group)) list(all = info$sample) else
    split(info$sample, as.character(info[[group]]))
  coords <- dplyr::bind_rows(lapply(names(groups), function(g) {
    out <- pcoa_coords(cmp, groups[[g]])
    out$group <- g
    out
  }))
  d <- dplyr::left_join(coords, info, by = "sample")
  axis_lab <- function(i) {
    if (is.null(group) && !is.na(d[[paste0("var_", i)]][1])) {
      sprintf("PCoA axis %d (%.0f%%)", i, 100 * d[[paste0("var_", i)]][1])
    } else {
      paste("PCoA axis", i)
    }
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$axis_1,
                                       y = .data$axis_2)) +
    point_geom(color, shape, size = 2.5) +
    point_layers(color, shape, palette, if (!is.null(color)) d[[color]],
                 n_shapes = if (is.null(shape)) 0 else
                   length(unique(d[[shape]]))) +
    ggplot2::labs(x = axis_lab(1), y = axis_lab(2),
                  title = paste0("PCoA of 1 - ", label)) +
    compare_theme()
  if (!is.null(group)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$group), scales = "free")
  }
  p
}

compare_network_plot <- function(cmp, info, label, metric, color, shape,
                                 threshold, sample_label, layout, palette) {
  samples <- info$sample
  nodes <- if (layout == "pcoa" && !metric %in% directional_metrics) {
    pcoa_coords(cmp, samples)
  } else if (layout == "pcoa") {
    sym <- cmp
    rev_val <- cmp$value[match(paste(cmp$sample_2, cmp$sample_1),
                               paste(cmp$sample_1, cmp$sample_2))]
    sym$value <- pmax(cmp$value, rev_val, na.rm = TRUE)
    pcoa_coords(sym, samples)
  } else {
    # around the circle grouped by colour (e.g. subject), then shape, so
    # that links within a group sit together
    keys <- c(list(info[[color %||% "sample"]], info[[shape %||% "sample"]]),
              list(samples))
    samples <- samples[do.call(order, unname(keys))]
    a <- 2 * pi * (seq_along(samples) - 1) / length(samples)
    tibble::tibble(sample = samples, axis_1 = cos(a), axis_2 = sin(a))
  }
  nodes <- dplyr::left_join(nodes, info, by = "sample")
  directional <- metric %in% directional_metrics
  edges <- cmp[!is.na(cmp$value) & cmp$value >= threshold, ]
  if (!directional) edges <- edges[edges$sample_1 < edges$sample_2, ]
  pos <- function(s, col) nodes[[col]][match(s, nodes$sample)]
  edges$x <- pos(edges$sample_1, "axis_1")
  edges$y <- pos(edges$sample_1, "axis_2")
  edges$xend <- pos(edges$sample_2, "axis_1")
  edges$yend <- pos(edges$sample_2, "axis_2")
  if (nrow(edges) == 0) {
    message("No pairs of samples with ", metric, " >= ", signif(threshold, 3),
            ".")
  }
  circle_labels <- !is.null(sample_label) && layout == "circle"
  p <- ggplot2::ggplot(nodes, ggplot2::aes(x = .data$axis_1,
                                           y = .data$axis_2)) +
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                   yend = .data$yend, colour = .data$value),
      inherit.aes = FALSE, linewidth = 0.7,
      arrow = if (directional) ggplot2::arrow(
        length = ggplot2::unit(2, "mm"), type = "closed"
      )
    ) +
    ggplot2::scale_colour_gradient(
      low = "grey75", high = "black", name = label, n.breaks = 3,
      labels = function(x) format(x, digits = 4, drop0trailing = TRUE)
    ) +
    point_geom(color, shape, size = 3) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(
      mult = if (circle_labels) 0.4 else 0.15
    )) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.1)) +
    point_layers(color, shape, palette, if (!is.null(color)) nodes[[color]],
                 n_shapes = if (is.null(shape)) 0 else
                   length(unique(nodes[[shape]]))) +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = paste0("Pairs with ", label, " \u2265 ",
                     signif(threshold, 3), " (", nrow(edges),
                     if (directional) " directed", " edges)")
    ) +
    compare_theme() +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank())
  if (circle_labels) {
    # labels outside the circle, reading away from it
    nodes$hjust <- ifelse(nodes$axis_1 < -0.05, 1,
                          ifelse(nodes$axis_1 > 0.05, 0, 0.5))
    p <- p + ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(x = .data$axis_1 * 1.07, y = .data$axis_2 * 1.07,
                   label = .data[[sample_label]], hjust = .data$hjust),
      size = 2.5, inherit.aes = FALSE, show.legend = FALSE
    )
  } else if (!is.null(sample_label)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = .data[[sample_label]]), size = 2.5,
      vjust = -1.2, inherit.aes = TRUE, show.legend = FALSE
    )
  }
  p
}
