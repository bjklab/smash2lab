test_that("signatures are read with their parameters and full hashes", {
  out <- suppressMessages(smash_aggregate(fixture_sigs()))
  expect_s3_class(out, "tbl_df")
  # each file holds a k = 31 and a k = 51 sketch
  expect_equal(nrow(out), 8)
  expect_setequal(out$k, c(31, 51))
  expect_true(all(out$scaled == 100))
  expect_true(all(out$seed == 42))
  expect_true(all(out$method == "abund"))
  expect_equal(out$sample_id[out$k == 31], c("isoA", "isoB", "isoC", "isoD"))
  expect_type(out$hashes, "list")
  expect_type(out$hashes[[1]], "character")
  expect_equal(out$n_hashes, lengths(out$hashes))
  expect_equal(lengths(out$abundances), out$n_hashes)
  expect_equal(out$est_bp, out$n_hashes * out$scaled)
  # hashes are exact, beyond the precision of doubles
  big <- out$hashes[[1]][nchar(out$hashes[[1]]) >= 17]
  expect_true(length(big) > 0)
  expect_true(all(grepl("^[0-9]+$", unlist(out$hashes))))
  # all hashes below max_hash for scaled = 100
  limit <- smash2lab:::pad_hash(smash2lab:::max_hash_for_scaled(100))
  expect_true(all(smash2lab:::pad_hash(unlist(out$hashes)) < limit))
})

test_that("the hash text matches the JSON exactly", {
  file <- file.path(fixture_sigs(), "isoA.sig.gz")
  txt <- paste(readLines(gzfile(file), warn = FALSE), collapse = "")
  mins <- regmatches(txt, regexpr('"mins":\\[[^]]*\\]', txt))
  first <- sub('"mins":\\[([0-9]+),.*', "\\1", mins)
  out <- smash_aggregate(file, k = 31)
  expect_equal(out$hashes[[1]][1], first)
  last <- sub('.*,([0-9]+)\\]$', "\\1", mins)
  expect_equal(utils::tail(out$hashes[[1]], 1), last)
})

test_that("filters by k, scaled, seed and method", {
  expect_equal(nrow(smash_aggregate(fixture_sigs(), k = 51)), 4)
  expect_error(smash_aggregate(fixture_sigs(), k = 21), "No sketches")
  expect_error(smash_aggregate(fixture_sigs(), method = "noabund"),
               "No sketches")
  expect_message(smash_aggregate(fixture_sigs()), "more than one setting")
})

test_that("min_abundance and downsample drop hashes", {
  all <- smash_aggregate(fixture_sigs(), k = 31)
  ab2 <- smash_aggregate(fixture_sigs(), k = 31, min_abundance = 2)
  # isoA's genome was written three times, isoC's twice: all abundance >= 2
  expect_equal(ab2$n_hashes[ab2$sample_id == "isoA"],
               all$n_hashes[all$sample_id == "isoA"])
  expect_equal(ab2$n_hashes[ab2$sample_id == "isoB"], 0)
  expect_equal(ab2$n_hashes_sketch, all$n_hashes)
  expect_true(all(unlist(ab2$abundances) >= 2))

  ds <- smash_aggregate(fixture_sigs(), k = 31, downsample = 1000)
  expect_true(all(ds$scaled == 1000))
  expect_true(all(ds$n_hashes < all$n_hashes))
  expect_true(all(mapply(function(a, b) all(a %in% b), ds$hashes,
                         all$hashes)))
  expect_error(smash_aggregate(fixture_sigs(), k = 31, downsample = 10),
               "upsampled")
})

test_that("noabund sketches and zip collections are read", {
  na <- smash_aggregate(test_path("fixtures", "isoA_noabund.sig"))
  expect_equal(na$method, "noabund")
  expect_null(na$abundances[[1]])
  expect_warning(smash_aggregate(test_path("fixtures", "isoA_noabund.sig"),
                                 min_abundance = 2), "ignored")
  ab <- smash_aggregate(fixture_sigs(), k = 31)
  expect_equal(na$hashes[[1]], ab$hashes[[1]])

  z <- suppressMessages(smash_aggregate(test_path("fixtures", "AB.zip")))
  expect_equal(nrow(z), 4)
  expect_setequal(z$sample_id, c("isoA", "isoB"))
  expect_equal(z$hashes[z$sample_id == "isoA" & z$k == 31][[1]],
               ab$hashes[[1]])
})

test_that("sample IDs come from sra2lab file names", {
  d <- new_tempdir()
  file.copy(file.path(fixture_sigs(), "isoA.sig.gz"),
            file.path(d, "SRR1_k31_scale100_seed42_abund.sig.gz"))
  out <- smash_aggregate(d, k = 31)
  expect_true(all(out$sample_id == "SRR1"))
  out <- smash_aggregate(d, k = 31, sample_pattern = "SRR[0-9]")
  expect_true(all(out$sample_id == "SRR1"))
  expect_warning(smash_aggregate(d, k = 31, sample_pattern = "ERR[0-9]"),
                 "did not match")
})

test_that("metadata is joined, with sample type, species and source", {
  out <- fixture_sketches()
  expect_true(all(out$sample_type == "isolate"))
  expect_equal(out$species, fixture_meta()$organism)
  expect_equal(out$sample_source, fixture_meta()$isolation_source)
  expect_equal(out$host_subject_id, c("P1", "P1", "P2", "P2"))

  meta <- fixture_meta()[-1, ]
  expect_warning(smash_aggregate(fixture_sigs(), metadata = meta,
                                 metadata_id = "id", k = 31),
                 "no row in `metadata`")
  dup <- rbind(fixture_meta(), fixture_meta()[1, ])
  expect_error(smash_aggregate(fixture_sigs(), metadata = dup,
                               metadata_id = "id", k = 31),
               "one row per sample")
})

test_that("sample_type is detected from the metadata or given", {
  meta <- fixture_meta()
  meta$BioSampleModel <- c("Microbe", "Microbe", "Metagenome or environmental",
                           NA)
  meta$library_source <- c(NA, NA, NA, "METAGENOMIC")
  out <- smash_aggregate(fixture_sigs(), metadata = meta, metadata_id = "id",
                         k = 31)
  expect_equal(out$sample_type,
               c("isolate", "isolate", "metagenome", "metagenome"))
  # metagenomes have no species
  expect_equal(out$species, c(meta$organism[1:2], NA, NA))

  out <- smash_aggregate(fixture_sigs(), k = 31, sample_type = "metagenome")
  expect_true(all(out$sample_type == "metagenome"))
  expect_error(smash_aggregate(fixture_sigs(), k = 31, sample_type = "nope"),
               "not found")

  meta <- fixture_meta()
  meta$BioSampleModel <- NULL
  meta$organism <- "human gut metagenome"
  out <- smash_aggregate(fixture_sigs(), metadata = meta, metadata_id = "id",
                         k = 31)
  expect_true(all(out$sample_type == "metagenome"))
})

test_that("smash_hashes() unnests one row per hash", {
  out <- fixture_sketches()
  h <- smash_hashes(out, keep = "host_subject_id")
  expect_equal(nrow(h), sum(out$n_hashes))
  expect_named(h, c("sample_id", "k", "scaled", "seed", "method",
                    "host_subject_id", "hash", "abundance"))
  expect_equal(h$hash[h$sample_id == "isoA"], out$hashes[[1]])
  h2 <- smash_hashes(out, min_abundance = 2)
  expect_true(all(h2$abundance >= 2))
})

test_that("the example data are installed", {
  expect_true(dir.exists(smash_example("signatures")))
  expect_true(file.exists(smash_example("runs")))
})

test_that("the isolate example data are installed", {
  skip_if_not(dir.exists(system.file("extdata", "smash_isolates",
                                     package = "smash2lab")))
  iso <- smash_aggregate(smash_example("isolates"),
                         metadata = smash_example("isolate_runs"), k = 51)
  expect_equal(nrow(iso), 30)
  expect_true(all(iso$sample_type == "isolate"))
  expect_false(anyNA(iso$species))
  expect_true("sample_type_metadata" %in% names(iso))
})
