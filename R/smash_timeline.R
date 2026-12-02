#' Plot a cohort's sampling timeline
#'
#' Draws one row per subject and one point per sample, placed at the sample's
#' collection day, so you can see at a glance how many samples each subject
#' gave, and when. Each row is labelled with the subject and its number of
#' samples. Points can be coloured by the sample's source (e.g. stool,
#' groin swab or a near-patient environmental surface) or, for cultured
#' isolates, by species, and their shape shows whether each sample is an
#' isolate (triangle) or a metagenome (circle).
#'
#' `data` is usually the output of [smash_aggregate()] with run metadata
#' joined (one row per sketch); it is reduced to one row per sample first, so
#' sketches of a sample at several k-mer sizes count once. Any data frame
#' with one or more rows per sample works, for example the run table from
#' `sra2lab::get_bioproject_runs()`, to show every sample in a BioProject,
#' sketched or not.
#'
#' Collection dates can be `Date`s or text in `YYYY-MM-DD`, `YYYY/MM/DD` or
#' `MM/DD/YYYY` form. Samples whose date is missing or cannot be read (for
#' example SRA's `"missing"` or a bare year) are left out, with a warning.
#'
#' **Isolates and metagenomes.** A cohort can hold both: metagenomes of a
#' subject's specimens, and the isolates cultured from them (or from their
#' environment). With a `sample_type` column (as made by
#' [smash_aggregate()]), isolates are drawn as triangles and metagenomes as
#' circles. `color_var = "species"` colours isolates by species, to follow
#' each organism through a subject's timeline, with metagenomes in grey; and
#' `facet_var = "species"` gives each species its own panel.
#'
#' @param data A data frame with sample, subject and collection date columns.
#' @param subject Column identifying the subject (e.g. patient or donor).
#'   Defaults to `"host_subject_id"`, the BioSample attribute in sra2lab run
#'   tables (also used for isolates prepared with lv2sra).
#' @param date Column with the collection date. Defaults to
#'   `"collection_date"`.
#' @param sample Column identifying the sample. Defaults to `"sample_id"`,
#'   as made by [smash_aggregate()]; use `"run_accession"` for an sra2lab
#'   run table.
#' @param site Optional column with the sampling site, the sample's source
#'   or another sample category (e.g. `"sample_source"` after
#'   [smash_aggregate()], or `"isolation_source"` in a run table). With
#'   `color_var = "site"` (the default), points are coloured by site, with a
#'   legend; without `site`, each subject has its own colour.
#' @param sample_type Column saying whether each sample is an `"isolate"` or
#'   a `"metagenome"`, which sets the point shapes. Defaults to
#'   `"sample_type"`, as made by [smash_aggregate()]; ignored if `data` has
#'   no such column. `NULL` draws every sample as a circle.
#' @param species Column with each isolate's species, for `color_var =
#'   "species"` and `facet_var = "species"`. Defaults to `"species"`, as made
#'   by [smash_aggregate()] (where metagenomes have `NA`).
#' @param color_var What the point colours show:
#'   \describe{
#'     \item{`"site"` (the default)}{the `site` column, or the subject when
#'       `site` is not given.}
#'     \item{`"species"`}{the `species` column: each isolate's species, with
#'       metagenomes (and isolates of unknown species) in grey.}
#'     \item{a column name}{a subject feature: a column of `data` with one
#'       value per subject, such as treatment arm, outcome or age.}
#'     \item{a vector}{a subject feature given directly, one value per row of
#'       `data`.}
#'   }
#'   A subject feature must have the same value in all of a subject's rows.
#'   Numeric features get a continuous colour scale, others a discrete one;
#'   missing values are grey.
#' @param color_label Legend title for a subject feature. Defaults to the
#'   column name, tidied (`"treatment_arm"` becomes "Treatment arm"), or
#'   "Subject feature" for a vector.
#' @param facet_var Optional variable to split the timeline into panels, one
#'   above the other in a single column, with one panel per value. It takes
#'   the same options as `color_var`: `"site"` for the `site` column or
#'   `"species"` for the `species` column (a subject then has a row in each
#'   panel it has samples in), a subject-level column of `data`, or a vector
#'   with one value per row of `data`. Each panel shows only its own
#'   subjects, and its height follows their number (with ggplot2 3.5.2 or
#'   later). Factor levels set the panel order; other values are sorted,
#'   with missing values last. `NULL` (the default) gives a single panel.
#' @param x_axis What the x axis shows:
#'   \describe{
#'     \item{`"subject-day"` (the default)}{days since each subject's first
#'       sample, so every subject starts at day 0.}
#'     \item{`"study-day"`}{days since the first sample in `data`, across all
#'       subjects, so each subject starts on the day they entered.}
#'     \item{`"calendar-day"`}{calendar dates.}
#'   }
#'   Can be abbreviated, e.g. `"study"`.
#' @param show_counts If `TRUE` (the default), each subject's label includes
#'   its number of samples.
#' @param sample_noun Word for samples in the labels, e.g. `"cultures"`.
#' @param point_size Size of the points.
#' @param palette A viridis palette option (`"turbo"`, `"viridis"`,
#'   `"magma"`, ...) for the point colours.
#'
#' @return A ggplot object. Add to or modify it as usual, and save it with
#'   [ggplot2::ggsave()].
#' @seealso [smash_aggregate()] to make `data`.
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"))
#' smash_timeline(sketches, site = "sample_source")
#'
#' # every run in the BioProject, from the run table alone
#' runs <- read.csv(smash_example("runs"))
#' smash_timeline(runs, sample = "run_accession", site = "isolation_source")
#'
#' # days since the cohort's first sample: shows when subjects entered
#' smash_timeline(runs, sample = "run_accession", x_axis = "study-day")
#'
#' # isolates and metagenomes, coloured by isolate species (made-up isolates)
#' cohort <- data.frame(
#'   sample_id = paste0("S", 1:8),
#'   host_subject_id = rep(c("P1", "P2"), each = 4),
#'   collection_date = as.Date("2025-01-01") + c(0, 0, 7, 14, 3, 3, 10, 20),
#'   sample_type = c("metagenome", "isolate", "isolate", "metagenome",
#'                   "metagenome", "isolate", "isolate", "isolate"),
#'   species = c(NA, "Klebsiella pneumoniae", "Klebsiella pneumoniae", NA,
#'               NA, "Enterococcus faecium", "Klebsiella pneumoniae",
#'               "Enterococcus faecium")
#' )
#' smash_timeline(cohort, color_var = "species")
smash_timeline <- function(data, subject = "host_subject_id",
                           date = "collection_date", sample = "sample_id",
                           site = NULL, sample_type = "sample_type",
                           species = "species", color_var = "site",
                           color_label = NULL, facet_var = NULL,
                           x_axis = c("subject-day", "study-day",
                                      "calendar-day"),
                           show_counts = TRUE, sample_noun = "samples",
                           point_size = 3, palette = "turbo") {
  check_data(data)
  check_string(subject, "subject")
  check_string(date, "date")
  check_string(sample, "sample")
  check_string(site, "site", null_ok = TRUE)
  x_axis <- match.arg(x_axis)
  check_flag(show_counts, "show_counts")
  check_cols(data, list(subject, date, sample, site))
  sample_type <- optional_col(data, sample_type, "sample_type", "sample_type")
  species <- optional_col(data, species, "species", "species")
  check_string(color_label, "color_label", null_ok = TRUE)
  feature <- timeline_var(data, color_var, "color_var")
  by_species <- identical(color_var, "species")
  if (by_species && is.null(species)) {
    stop("`color_var = \"species\"` needs a `species` column.", call. = FALSE)
  }
  if (is.null(feature) && !is.null(color_label)) {
    warning("`color_label` is ignored with `color_var = \"", color_var,
            "\"`.", call. = FALSE)
  }
  if (!is.null(feature)) {
    feature$label <- color_label %||% feature$label
  }
  facet <- if (!is.null(facet_var)) {
    timeline_var(data, facet_var, "facet_var")
  }
  if (identical(facet_var, "site")) {
    if (is.null(site)) {
      stop("`facet_var = \"site\"` needs a `site` column.", call. = FALSE)
    }
    facet <- list(values = data[[site]], subject_level = FALSE)
  }
  if (identical(facet_var, "species")) {
    if (is.null(species)) {
      stop("`facet_var = \"species\"` needs a `species` column.",
           call. = FALSE)
    }
    sp <- species_values(data, species, sample_type)
    is_meta <- if (is.null(sample_type)) rep(FALSE, nrow(data)) else
      !is.na(data[[sample_type]]) & data[[sample_type]] == "metagenome"
    sp[is.na(sp)] <- ifelse(is_meta[is.na(sp)], "Metagenome",
                            "(unknown species)")
    facet <- list(values = sp, subject_level = FALSE)
  }

  d <- tibble::tibble(
    sample = as.character(data[[sample]]),
    subject = as.character(data[[subject]]),
    date = as_date(data[[date]]),
    site = if (is.null(site)) NA_character_ else as.character(data[[site]]),
    type = if (is.null(sample_type)) NA_character_ else
      as.character(data[[sample_type]]),
    species = if (is.null(species)) NA_character_ else
      species_values(data, species, sample_type),
    feature = if (is.null(feature)) NA else feature$values,
    facet = if (is.null(facet)) "all" else facet$values
  )
  d <- dplyr::distinct(d)
  check_subject_level(d, "feature", "color_var", !is.null(feature))
  check_subject_level(d, "facet", "facet_var",
                      !is.null(facet) && facet$subject_level)
  if (anyDuplicated(d$sample)) {
    stop("Some samples have more than one subject, date, site, sample type, ",
         "species or facet in `data`.", call. = FALSE)
  }
  dropped <- is.na(d$date) | is.na(d$subject)
  if (any(dropped)) {
    warning(sum(dropped), " sample(s) with a missing subject or unreadable ",
            "date were left out.", call. = FALSE)
    d <- d[!dropped, ]
  }
  if (nrow(d) == 0) {
    stop("No samples with both a subject and a readable date.", call. = FALSE)
  }
  d$facet <- facet_factor(d$facet)

  d <- dplyr::mutate(
    d,
    first = min(.data$date),
    n = dplyr::n(),
    day = as.numeric(.data$date - .data$first),
    .by = "subject"
  )
  d$label <- if (show_counts) {
    # "1 sample", "2 samples"
    noun <- ifelse(d$n == 1, sub("s$", "", sample_noun), sample_noun)
    paste0(d$subject, "<br>(", d$n, " ", noun, ")")
  } else {
    d$subject
  }
  d$x <- switch(x_axis,
    "subject-day" = d$day,
    "study-day" = as.numeric(d$date - min(d$date)),
    "calendar-day" = d$date
  )

  # One row per subject and facet panel. Rows are numbered from the bottom
  # of the last panel up, so that within each panel subjects run top to
  # bottom by first sample, then name; with free y scales each panel shows
  # only its own rows.
  rows <- dplyr::distinct(d, .data$facet, .data$label, .data$first,
                          .data$subject)
  rows <- rows[order(rows$facet, rows$first, rows$subject), ]
  rows$row <- rev(seq_len(nrow(rows)))
  d <- dplyr::left_join(d, rows[c("facet", "label", "row")],
                        by = c("facet", "label"))
  # Spread samples from the same subject and day (e.g. several sites, or a
  # specimen and its isolates) vertically, so they do not hide each other.
  d <- d[order(-d$row, d$x, d$type, d$site, d$species, d$sample), ]
  d <- dplyr::mutate(
    d,
    y = .data$row +
      (dplyr::row_number() - (dplyr::n() + 1) / 2) *
      min(0.15, 0.6 / dplyr::n()),
    .by = c("row", "x")
  )
  # Half a row of space above and below each panel's rows.
  bounds <- tibble::tibble(
    facet = rep(rows$facet, 2),
    y = c(rows$row - 0.5, rows$row + 0.5)
  )

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_blank(data = bounds, ggplot2::aes(y = .data$y),
                        inherit.aes = FALSE) +
    ggplot2::scale_y_continuous(breaks = rows$row, labels = rows$label,
                                expand = c(0, 0))
  if (!is.null(facet)) {
    p <- p + facet_rows(length(levels(d$facet)))
  }
  colour_by <- if (by_species) "species" else if (!is.null(feature))
    "feature" else if (is.null(site)) "subject" else "site"
  use_shape <- !is.null(sample_type) && any(!is.na(d$type))
  # the shape legend only when the sample types differ
  shape_legend <- use_shape && length(unique(shape_label(d$type))) > 1
  if (use_shape) {
    d$shape <- shape_label(d$type)
    p <- p + ggplot2::geom_point(
      data = d,
      ggplot2::aes(fill = .data[[colour_by]], shape = .data$shape),
      colour = "black", size = point_size
    ) +
      ggplot2::scale_shape_manual(values = c(Metagenome = 21, Isolate = 24,
                                             Other = 22, Unknown = 23),
                                  drop = TRUE)
  } else {
    p <- p + ggplot2::geom_point(ggplot2::aes(fill = .data[[colour_by]]),
                                 shape = 21, colour = "black",
                                 size = point_size)
  }
  p <- p + switch(colour_by,
    subject = {
      subjects <- sort(unique(d$subject))
      ggplot2::scale_fill_manual(
        values = stats::setNames(scales_viridis(length(subjects), palette),
                                 subjects),
        guide = "none"
      )
    },
    species = species_scale(d$species, d$type, palette),
    site = ggplot2::scale_fill_viridis_d(option = palette, end = 0.9,
                                         na.value = "grey60"),
    feature = if (is.numeric(d$feature)) {
      ggplot2::scale_fill_viridis_c(option = palette, end = 0.9,
                                    na.value = "grey60")
    } else {
      ggplot2::scale_fill_viridis_d(option = palette, end = 0.9,
                                    na.value = "grey60")
    }
  )
  # Filled legend keys whatever the shape: show the fill legend's keys as
  # circles.
  # long legends wrap onto rows of three keys
  if (colour_by != "subject") {
    n_fill <- length(unique(d[[colour_by]]))
    fill_guide <- if (is.numeric(d[[colour_by]])) {
      ggplot2::guide_colourbar(order = 1)
    } else {
      ggplot2::guide_legend(override.aes = list(shape = 21), order = 1,
                            nrow = if (n_fill > 4) ceiling(n_fill / 3))
    }
    p <- p + ggplot2::guides(
      fill = fill_guide,
      shape = if (shape_legend) ggplot2::guide_legend(order = 2) else "none"
    )
  } else if (!shape_legend) {
    p <- p + ggplot2::guides(shape = "none")
  }
  p +
    ggplot2::labs(
      x = switch(x_axis,
        "subject-day" = "Days since subject's first sample",
        "study-day" = "Days since study's first sample",
        "calendar-day" = "Collection date"
      ),
      y = NULL,
      fill = switch(colour_by, subject = NULL, site = pretty_name(site),
                    species = "Isolate species", feature = feature$label),
      shape = if (shape_legend) "Sample type"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = if (colour_by == "subject" && !shape_legend) "none"
        else "bottom",
      legend.box = "vertical",
      legend.title.position = "top",
      legend.text = ggtext::element_markdown(),
      panel.grid.major.y = ggplot2::element_line(linewidth = 1,
                                                 colour = "grey"),
      panel.grid.minor.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor.x = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.ticks.x = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(colour = "black"),
      axis.text.y = ggtext::element_markdown(colour = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = "black", hjust = 0,
                                         face = "bold")
    )
}

# Internal helpers ---------------------------------------------------------

# Isolate species, or NA for metagenomes (when `sample_type` is known).
species_values <- function(data, species, sample_type) {
  sp <- as.character(data[[species]])
  if (!is.null(sample_type)) {
    type <- as.character(data[[sample_type]])
    sp[!is.na(type) & type == "metagenome"] <- NA_character_
  }
  sp
}

shape_label <- function(type) {
  out <- ifelse(is.na(type), "Unknown",
                ifelse(type == "isolate", "Isolate",
                       ifelse(type == "metagenome", "Metagenome", "Other")))
  factor(out, levels = c("Metagenome", "Isolate", "Other", "Unknown"))
}

# Fill scale for isolate species: viridis colours for the species, grey for
# metagenomes and isolates of unknown species.
species_scale <- function(species, type, palette) {
  sp <- sort(unique(species[!is.na(species)]))
  values <- stats::setNames(scales_viridis(max(1, length(sp)), palette),
                            NULL)[seq_along(sp)]
  names(values) <- sp
  ggplot2::scale_fill_manual(values = values, na.value = "grey80",
                             na.translate = TRUE,
                             labels = function(x) ifelse(is.na(x),
                               "Metagenome or unknown", md_italic(x)),
                             breaks = c(sp, NA))
}

# A `color_var` or `facet_var`: NULL for "site" or "species", otherwise a
# list of the values (one per row of `data`), a default label, and
# `subject_level = TRUE`.
timeline_var <- function(data, var, arg) {
  bad <- function(why) {
    stop("`", arg, "` must be \"site\", \"species\", a column of `data`, or ",
         "a vector with one value per row of `data`; ", why, call. = FALSE)
  }
  if (is.character(var) && length(var) == 1 &&
      (var %in% c("site", "species") || var %in% names(data) ||
       nrow(data) != 1)) {
    if (var %in% c("site", "species")) return(NULL)
    if (!var %in% names(data)) {
      bad(paste0("column `", var, "` not found."))
    }
    values <- data[[var]]
    label <- pretty_name(var)
  } else {
    if (!is.atomic(var) || is.null(var) || length(var) != nrow(data)) {
      bad(paste0("got ", length(var), " value(s) for ", nrow(data),
                 " row(s)."))
    }
    values <- var
    label <- "Subject feature"
  }
  # dates are shown as categories
  if (inherits(values, c("Date", "POSIXt"))) values <- as.character(values)
  list(values = values, label = label, subject_level = TRUE)
}

# Stop if column `col` of the per-sample table `d` varies within a subject.
check_subject_level <- function(d, col, arg, check = TRUE) {
  if (!check) return(invisible())
  varies <- unique(d$subject[!is.na(d$subject) & duplicated(d$subject) &
    !duplicated(d[c("subject", col)])])
  if (length(varies) > 0) {
    stop("`", arg, "` must be a subject feature, with one value per ",
         "subject, but it varies within ", length(varies), " subject(s): ",
         paste(utils::head(varies, 5), collapse = ", "),
         if (length(varies) > 5) ", ...", ".", call. = FALSE)
  }
  invisible()
}

# Facet values as a factor: factor levels kept, other values sorted, and
# missing values last, as "(missing)".
facet_factor <- function(x) {
  f <- if (is.factor(x)) droplevels(x) else factor(x)
  if (anyNA(f)) {
    levels(f) <- c(levels(f), "(missing)")
    f[is.na(f)] <- "(missing)"
  }
  f
}

# One column of panels, one per facet value, with free y scales. Where
# ggplot2 supports it (>= 3.5.2), panel heights follow their number of rows.
facet_rows <- function(n) {
  args <- list(facets = ggplot2::vars(.data$facet), ncol = 1,
               scales = "free_y")
  if ("space" %in% names(formals(ggplot2::facet_wrap))) {
    args$space <- "free_y"
  }
  do.call(ggplot2::facet_wrap, args)
}

# n colours from a viridis palette option, via ggplot2's own scale.
scales_viridis <- function(n, option) {
  pal <- ggplot2::scale_fill_viridis_d(option = option)$palette
  pal(n)
}
