fixture_sigs <- function() test_path("fixtures", "sigs")
fixture_compare <- function(name) {
  test_path("fixtures", "compare", paste0("cmp_", name, ".csv"))
}

# Four synthetic "isolates": isoB is isoA with 0.1% of bases changed, isoC a
# 75% fragment of isoA with 1% changed, and isoD an unrelated genome.
fixture_meta <- function() {
  data.frame(
    id = c("isoA", "isoB", "isoC", "isoD"),
    BioSampleModel = "Microbe",
    organism = c("Klebsiella pneumoniae", "Klebsiella pneumoniae",
                 "Klebsiella pneumoniae", "Escherichia coli"),
    isolation_source = c("Stool", "Bed rail", "Stool", "Stool"),
    host_subject_id = c("P1", "P1", "P2", "P2"),
    collection_date = c("2025-01-01", "2025-01-05", "2025-01-03",
                        "2025-01-09")
  )
}

fixture_sketches <- function(k = 31, ...) {
  smash_aggregate(fixture_sigs(), metadata = fixture_meta(),
                  metadata_id = "id", k = k, ...)
}

new_tempdir <- function() {
  d <- tempfile("smash2lab-")
  dir.create(d)
  d
}
