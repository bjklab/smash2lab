# Sketch 30 example isolate runs of BioProject PRJNA1570337 with sourmash,
# via sra2lab (conda environments sra_env and smash_env), at k = 31 and 51,
# scaled = 100 (fine enough to resolve strains). Run from the package root:
#   Rscript data-raw/sketch_isolate_runs.R [part] [n_parts]
# The run table was saved with
#   runs <- sra2lab::get_bioproject_runs("PRJNA1570337")
#   write.csv(runs, "inst/extdata/PRJNA1570337_runs.csv", row.names = FALSE)
args <- as.integer(commandArgs(trailingOnly = TRUE))
part <- if (length(args) >= 1) args[1] else 1L
n_parts <- if (length(args) >= 2) args[2] else 1L
runs <- read.csv("inst/extdata/PRJNA1570337_runs.csv")
isolate_runs <- c(
  # P007: Enterococcus faecium, then Pseudomonas aeruginosa
  "SRR42080300", "SRR42080293", "SRR42080324", "SRR42080290", "SRR42080287",
  "SRR42080266", "SRR42080269", "SRR42080285",
  "SRR42080252", "SRR42080112", "SRR42080113",
  # P011: Enterococcus faecium
  "SRR42080207", "SRR42080197", "SRR42080279", "SRR42080114", "SRR42080243",
  # P005: Klebsiella aerogenes, Escherichia coli
  "SRR42080315", "SRR42080226", "SRR42080237", "SRR42080127", "SRR42080179",
  # P008: Staphylococcus aureus, Pseudomonas aeruginosa
  "SRR42080235", "SRR42080180", "SRR42080296", "SRR42080256", "SRR42080143",
  # P027: Staphylococcus aureus
  "SRR42080165", "SRR42080234", "SRR42080232", "SRR42080313"
)
stopifnot(length(isolate_runs) == 30, all(isolate_runs %in% runs$run_accession))
mine <- isolate_runs[seq_along(isolate_runs) %% n_parts == part %% n_parts]
res <- sra2lab::smash_stream(runs[runs$run_accession %in% mine, ],
                             k = c(31, 51), scaled = 100, method = "abund",
                             seed = 42, outdir = "data-raw/smash_isolates",
                             quiet = TRUE)
print(res, n = Inf)
