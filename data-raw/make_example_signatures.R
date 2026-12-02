# Make the example signatures shipped in inst/extdata/smash from the sketches
# made by data-raw/sketch_example_runs.R (k = 31 and 51, scaled = 1000, with
# abundances): keep k-mers seen at least twice (sourmash sig filter -m 2),
# then downsample to scaled = 10000 (sourmash sig downsample), so that the
# package stays small. Run from the package root, with sra2lab's smash_env:
#   Rscript data-raw/make_example_signatures.R
conda <- sra2lab::conda_bin()
sourmash <- function(...) {
  status <- system2(conda, c("run", "-n", "smash_env", "sourmash", "-q", ...))
  if (status != 0) stop("sourmash failed: ", paste(..., collapse = " "))
}
outdir <- "inst/extdata/smash"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(outdir, full.names = TRUE))
sigs <- list.files("data-raw/smash", "\\.sig$", full.names = TRUE)
stopifnot(length(sigs) == 36)
for (sig in sigs) {
  filtered <- tempfile(fileext = ".sig")
  sourmash("sig", "filter", "-m", "2", sig, "-o", filtered)
  out <- file.path(outdir, sub("_scale1000_", "_scale10000_",
                               paste0(basename(sig), ".gz")))
  sourmash("sig", "downsample", "--scaled", "10000", filtered, "-o", out)
  unlink(filtered)
}
print(file.size(list.files(outdir, full.names = TRUE)))
