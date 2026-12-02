# Sketch the 18 example runs of BioProject PRJNA1556220 with sourmash, via
# sra2lab (conda environments sra_env and smash_env), at k = 31 and 51.
# Run from the package root with
#   Rscript data-raw/sketch_example_runs.R [part] [n_parts]
# e.g. four parts in four terminals, to stream several runs at once.
args <- as.integer(commandArgs(trailingOnly = TRUE))
part <- if (length(args) >= 1) args[1] else 1L
n_parts <- if (length(args) >= 2) args[2] else 1L
runs <- read.csv("inst/extdata/PRJNA1556220_runs.csv")
example_runs <- c(
  "SRR41520862", "SRR41520863", "SRR41520865", "SRR41520867", "SRR41520868",
  "SRR41520869", "SRR41520870", "SRR41520873", "SRR41520874", "SRR41520876",
  "SRR41520878", "SRR41520879", "SRR41520882", "SRR41520884", "SRR41520894",
  "SRR41520897", "SRR41520902", "SRR41520919"
)
mine <- example_runs[seq_along(example_runs) %% n_parts == part %% n_parts]
res <- sra2lab::smash_stream(runs[runs$run_accession %in% mine, ],
                             k = c(31, 51), scaled = 1000, method = "abund",
                             seed = 42, outdir = "data-raw/smash", quiet = TRUE)
print(res, n = Inf)
