# Make the isolate signatures shipped in inst/extdata/smash_isolates from the
# sketches made by data-raw/sketch_isolate_runs.R (k = 31 and 51,
# scaled = 100, with abundances): keep k-mers seen at least `min_abund`
# times (sourmash sig filter -m), dropping k-mers of sequencing errors, then
# downsample to `scaled` (sourmash sig downsample), so that the package
# stays small. Run from the package root, with sra2lab's smash_env:
#   Rscript data-raw/make_isolate_signatures.R
min_abund <- 5L
scaled <- 1000L
conda <- sra2lab::conda_bin()
sourmash <- function(...) {
  status <- system2(conda, c("run", "-n", "smash_env", "sourmash", "-q", ...))
  if (status != 0) stop("sourmash failed: ", paste(..., collapse = " "))
}
outdir <- "inst/extdata/smash_isolates"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(outdir, full.names = TRUE))
sigs <- list.files("data-raw/smash_isolates", "\\.sig$", full.names = TRUE)
stopifnot(length(sigs) == 60)
for (sig in sigs) {
  filtered <- tempfile(fileext = ".sig")
  sourmash("sig", "filter", "-m", min_abund, sig, "-o", filtered)
  out <- file.path(outdir, sub("_scale100_", paste0("_scale", scaled, "_"),
                               paste0(basename(sig), ".gz")))
  sourmash("sig", "downsample", "--scaled", scaled, filtered, "-o", out)
  unlink(filtered)
}
print(sum(file.size(list.files(outdir, full.names = TRUE))))
