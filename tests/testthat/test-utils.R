test_that("dates are parsed in common forms", {
  d <- smash2lab:::as_date(c("2025-09-10", "2025/09/10", "09/10/2025",
                             "missing", NA, "2025"))
  expect_equal(d[1:3], rep(as.Date("2025-09-10"), 3))
  expect_true(all(is.na(d[4:6])))
  expect_error(smash2lab:::as_date(45000), "ambiguous")
})

test_that("hashes compare as numbers when padded", {
  h <- c("9", "10", "18446744073709551615", "184467440737095520")
  expect_equal(order(smash2lab:::pad_hash(h)), c(1, 2, 4, 3))
  expect_equal(smash2lab:::max_hash_for_scaled(100), "184467440737095520")
  expect_equal(smash2lab:::max_hash_for_scaled(1000), "18446744073709552")
  expect_equal(smash2lab:::scaled_from_max_hash("18446744073709552"), 1000)
  expect_true(is.na(smash2lab:::scaled_from_max_hash("0")))
})

test_that("sample types are classified", {
  expect_equal(
    smash2lab:::classify_type(c("Microbe", "Metagenome or environmental",
                                "GENOMIC", "METAGENOMIC", "Human", NA)),
    c("isolate", "metagenome", "isolate", "metagenome", NA, NA)
  )
})

test_that("ANI is estimated as sourmash does", {
  expect_equal(smash2lab:::containment_to_ani(c(1, 0, NA), 31), c(1, 0, NA))
  expect_equal(smash2lab:::jaccard_to_ani(0.5, 31), (2 / 3)^(1 / 31))
})
