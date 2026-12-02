test_that("smash_compare() matches sourmash compare", {
  sk <- fixture_sketches()
  cmp <- smash_compare(sk)
  expect_equal(nrow(cmp), 4 * 3)
  ids <- sk$sample_id
  check <- function(metric, file) {
    ref <- as.matrix(utils::read.csv(fixture_compare(file),
                                     check.names = FALSE))
    m <- smash_compare_matrix(cmp, metric, samples = ids)
    expect_equal(unname(m), unname(ref), tolerance = 1e-12,
                 label = metric)
  }
  check("angular_similarity", "sim")
  check("jaccard", "jac")
  check("containment", "cont")
  check("max_containment", "maxc")
  check("avg_containment", "avgc")
  check("jaccard_ani", "ani")
  check("containment_ani", "cont_ani")
  check("max_containment_ani", "maxc_ani")
  check("avg_containment_ani", "avgc_ani")
})

test_that("containment is the fraction of sample_1 found in sample_2", {
  cmp <- smash_compare(fixture_sketches())
  ac <- cmp[cmp$sample_1 == "isoC" & cmp$sample_2 == "isoA", ]
  expect_equal(ac$containment, ac$n_shared / ac$n_hashes_1)
  # the fragment isoC is mostly contained in isoA, not the reverse
  ca <- cmp[cmp$sample_1 == "isoA" & cmp$sample_2 == "isoC", ]
  expect_gt(ac$containment, ca$containment)
  expect_equal(cmp$host_subject_id_1[1], "P1")
  expect_equal(attr(cmp, "sketch")$k, 31)
})

test_that("smash_compare() checks its input", {
  expect_error(smash_compare(suppressMessages(smash_aggregate(fixture_sigs()))),
               "more than one sketch")
  sk <- fixture_sketches()
  sk2 <- sk
  sk2$k[1] <- 51
  expect_error(smash_compare(sk2), "more than one `k`")
  expect_error(smash_compare(sk[1, ]), "at least two")
  ds <- sk
  ds[1, ] <- smash_aggregate(fixture_sigs(), metadata = fixture_meta(),
                             metadata_id = "id", k = 31,
                             downsample = 1000)[1, ]
  expect_message(cmp <- smash_compare(ds), "downsampled")
})

test_that("noabund sketches have no angular similarity", {
  na <- smash_aggregate(c(test_path("fixtures", "isoA_noabund.sig"),
                          file.path(fixture_sigs(), "isoB.sig.gz")), k = 31)
  na$sample_id <- c("a", "b")
  cmp <- smash_compare(na)
  expect_true(all(is.na(cmp$angular_similarity)))
  expect_false(anyNA(cmp$jaccard))
})

test_that("smash_read_compare() reads sourmash compare output", {
  sk <- fixture_sketches()
  cmp <- smash_compare(sk)
  r <- smash_read_compare(fixture_compare("cont"), "containment", data = sk)
  expect_equal(nrow(r), 12)
  x <- merge(r, cmp, by = c("sample_1", "sample_2"))
  expect_equal(x$containment.x, x$containment.y, tolerance = 1e-12)
  expect_true("host_subject_id_1" %in% names(r))

  d <- smash_read_compare(test_path("fixtures", "compare", "cmp_dist.csv"),
                          "jaccard", distance = TRUE)
  x <- merge(d, cmp, by = c("sample_1", "sample_2"))
  expect_equal(x$jaccard.x, x$jaccard.y, tolerance = 1e-12)
})
