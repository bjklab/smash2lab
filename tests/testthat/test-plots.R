test_that("smash_timeline() draws isolates by species and source", {
  sk <- fixture_sketches()
  p <- smash_timeline(sk, site = "sample_source")
  expect_s3_class(p, "ggplot")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  p <- smash_timeline(sk, color_var = "species")
  b <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(b$data[[2]]$fill)), 2)
  p <- smash_timeline(sk, facet_var = "species")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  expect_error(smash_timeline(sk[setdiff(names(sk), "species")],
                              color_var = "species"), "needs a `species`")
  expect_error(smash_timeline(sk, species = "nope"), "not found")
  # a run table, without sample type or species
  runs <- utils::read.csv(smash_example("runs"))
  p <- smash_timeline(runs, sample = "run_accession",
                      site = "isolation_source")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("smash_timeline() draws metagenomes and isolates with shapes", {
  cohort <- data.frame(
    sample_id = paste0("S", 1:4), host_subject_id = c("A", "A", "B", "B"),
    collection_date = as.Date("2025-01-01") + 0:3,
    sample_type = c("metagenome", "isolate", "metagenome", "isolate"),
    species = c(NA, "E. coli", NA, "K. pneumoniae")
  )
  p <- smash_timeline(cohort, color_var = "species")
  b <- ggplot2::ggplot_build(p)
  pts <- b$data[[2]]
  expect_setequal(pts$shape, c(21, 24))
  expect_equal(sum(pts$fill == "grey80"), 2)
})

test_that("smash_heatmap() shows hashes across samples", {
  sk <- fixture_sketches(k = 51)
  p <- smash_heatmap(sk, subject = "host_subject_id",
                     time = "collection_date", site = "sample_source")
  expect_s3_class(p, "ggplot")
  d <- p$data
  expect_equal(length(unique(d$hash)), 50)
  # "shared" hashes are in 2 or 3 of the 4 samples
  n <- tapply(!is.na(d$value), d$hash, sum)
  expect_true(all(n >= 2 & n <= 3))

  p <- smash_heatmap(sk, reference = "isoD", top_n = 10)
  expect_true(all(!is.na(p$data$value[p$data$sample == "isoD"])))
  expect_true(all(is.na(p$data$value[p$data$sample == "isoA"])))

  p <- smash_heatmap(sk, select = "prevalent", value = "log10", top_n = 5,
                     cluster = "both", subject = "host_subject_id")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")

  chosen <- data.frame(hash = sk$hashes[[4]][1:5], group = "isoD")
  p <- smash_heatmap(sk, hashes = chosen)
  expect_equal(unique(p$data$group), "isoD")
  expect_error(smash_heatmap(sk, reference = "nope"), "not found")
})

test_that("smash_compare_plot() draws all four types", {
  cmp <- smash_compare(fixture_sketches(k = 51))
  for (type in c("matrix", "distribution", "ordination", "network")) {
    p <- suppressMessages(smash_compare_plot(
      cmp, "jaccard", type = type, subject = "host_subject_id",
      time = "collection_date"
    ))
    expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  }
  p <- smash_compare_plot(cmp, "containment_ani", type = "network",
                          threshold = 0.99, sample_label = "sample_id")
  expect_equal(sum(!is.na(p$layers[[1]]$data$value)), 2)
  p <- smash_compare_plot(cmp, "jaccard_ani", type = "distribution",
                          subject = "host_subject_id", group = "species")
  expect_equal(unique(p$data$group), "Klebsiella pneumoniae")
  expect_error(smash_compare_plot(cmp, "containment", type = "ordination"),
               "symmetric")
  expect_error(smash_compare_plot(cmp, subject = "nope"), "keep")
})

test_that("circle networks group samples and label them outside", {
  cmp <- smash_compare(fixture_sketches(k = 31), keep = c("species",
                                                         "host_subject_id"))
  p <- smash_compare_plot(cmp, "jaccard", type = "network",
                          subject = "host_subject_id", shape = "species",
                          threshold = 0.5, layout = "circle",
                          sample_label = "species")
  expect_s3_class(p, "ggplot")
  # samples of one subject are adjacent around the circle
  ord <- p$data$host_subject_id
  expect_equal(sum(ord[-1] != ord[-length(ord)]),
               length(unique(ord)) - 1)
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomText"),
                         logical(1))))
})

test_that("timelines show the sample-type legend only for mixed types", {
  d <- data.frame(sample_id = c("a", "b", "c"),
                  host_subject_id = c("s1", "s1", "s2"),
                  collection_date = c("2025-01-01", "2025-01-03",
                                      "2025-01-02"),
                  sample_type = "isolate",
                  species = c("E. coli", "E. coli", "K. pneumoniae"))
  b <- ggplot2::ggplot_build(smash_timeline(d, color_var = "species"))
  expect_false("shape" %in% names(b$plot$guides$guides))
  expect_null(b$plot$labels$shape)
})
