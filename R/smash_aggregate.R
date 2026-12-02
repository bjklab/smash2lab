#' Combine sourmash signatures and join sample metadata
#'
#' Reads sourmash signatures (one `.sig` file per sample and setting, as
#' written by `sra2lab::smash_runs()`, `smash_stream()` and `smash_local()`,
#' or any other sourmash signature files) into one tibble with a row per
#' sketch. Each row holds the sketch's parameters, its full list of hashes
#' (and their abundances), what was sketched (a cultured isolate or a
#' metagenome, the sample's source and, for an isolate, its species) and the
#' sample's metadata.
#'
#' The steps are:
#' \enumerate{
#'   \item **Read.** Every signature file is read in R (no sourmash needed):
#'     `.sig` and `.sig.gz` JSON files, and sourmash `.zip` collections. A
#'     file can hold several sketches (e.g. k = 21, 31 and 51); each becomes
#'     a row. Only FracMinHash (`scaled`) sketches are read; `num` sketches
#'     are skipped with a warning.
#'   \item **Sketch parameters.** `k` (the k-mer size), `scaled`, `seed`,
#'     `molecule` (`"DNA"`, or a protein alphabet), `method` (`"abund"` if the
#'     sketch tracks k-mer abundance, otherwise `"noabund"`) and `md5sum` are
#'     taken from the sketch itself, not from the file name.
#'   \item **Hashes.** `hashes` is a list column holding each sketch's hashes
#'     (the hashed k-mers it kept), as decimal text: they are unsigned 64-bit
#'     integers, too large for R's numbers to hold exactly. `abundances`
#'     holds the matching k-mer counts for `"abund"` sketches (`NULL` for
#'     `"noabund"`). Use [smash_hashes()] for one row per sketch and hash,
#'     e.g. to assign hashes to strains (at k = 51) or species (at k = 31)
#'     later, and [smash_compare()] to compare sketches.
#'   \item **Low-abundance k-mers.** Sketches of sequencing reads (rather than
#'     assemblies) include k-mers made by sequencing errors, which are seen
#'     only once. `min_abundance = 2` drops hashes seen fewer than 2 times
#'     (in `"abund"` sketches), which removes most of them; it makes
#'     isolates from the same strain look much more alike. `n_hashes_sketch`
#'     keeps the number of hashes before this filter.
#'   \item **Downsampling.** `downsample` keeps only the hashes a sketch at a
#'     larger `scaled` would have kept, as `sourmash sig downsample` does,
#'     e.g. to compare sketches made at different `scaled` values, or to
#'     make large metagenome sketches smaller.
#'   \item **Sample IDs.** For files named as sra2lab names them,
#'     `<id>_k<k>_scale<scaled>_seed<seed>_<method>.sig`, `sample_id` is
#'     `<id>` (the run accession, or the specimen ID for local reads).
#'     Otherwise it is the signature's name (set by `sourmash sketch
#'     --name`), or failing that the file name without its extension. Give
#'     `sample_pattern`, a regular expression, to extract it from the file
#'     path instead.
#'   \item **Metadata.** With `metadata`, sample metadata is left-joined by
#'     `sample_id` = `metadata[[metadata_id]]`. Samples without a metadata
#'     row are kept (with `NA`s) and reported with a warning.
#'   \item **What was sketched.** Three columns describe the sample:
#'     \describe{
#'       \item{`sample_type`}{`"isolate"` (a cultured microbe) or
#'         `"metagenome"`. With `sample_type = NULL` (the default) it is
#'         worked out from the metadata: the BioSample package
#'         (`BioSampleModel` in an sra2lab run table: `"Microbe, viral or
#'         environmental"` for an isolate, `"Metagenome or environmental"`
#'         for a metagenome), else
#'         `library_source` (`"GENOMIC"` or `"METAGENOMIC"`), else an
#'         `organism` ending in "metagenome". Give a column name to use your
#'         own, or `"isolate"` or `"metagenome"` for all samples.}
#'       \item{`species`}{for isolates, the organism (the `species` column,
#'         `"organism"` by default, which for a Microbe BioSample is the
#'         isolate's species, e.g. "Klebsiella pneumoniae"); `NA` for
#'         metagenomes, whose `organism` is a metagenome type such as "human
#'         gut metagenome".}
#'       \item{`sample_source`}{the sample's source (the `source` column,
#'         `"isolation_source"` by default): the specimen a metagenome was
#'         sequenced from, or the specimen an isolate was cultured from.}
#'     }
#' }
#'
#' @param signatures The sourmash signatures: a directory (all files in it
#'   matching `pattern` are read), or a character vector of signature files.
#' @param metadata Optional sample metadata: a data frame, or the path to a
#'   CSV or TSV file, with one row per sample. The run table from
#'   `sra2lab::get_bioproject_runs()` works directly, for isolate (Microbe)
#'   and metagenome BioProjects alike.
#' @param metadata_id Column of `metadata` holding the sample IDs that match
#'   `sample_id`. Defaults to `"run_accession"`, as in an sra2lab run table;
#'   for `sra2lab::smash_local()` signatures, use the specimen ID column.
#' @param k,scaled,seed Optional k-mer size(s), scaled value(s) and seed(s)
#'   to keep, for signatures made at several settings. `NULL` (the default)
#'   keeps all.
#' @param method Optional `"abund"` or `"noabund"`, to keep only sketches
#'   with or without k-mer abundances. `NULL` keeps both.
#' @param min_abundance Drop hashes seen fewer than this many times, in
#'   sketches with abundances. Defaults to 1 (keep all). See Details.
#' @param downsample Optional scaled value to downsample every sketch to. It
#'   must be at least each sketch's own `scaled`.
#' @param sample_type `NULL` (the default) to work out whether each sample is
#'   an isolate or a metagenome from the metadata; a column of `metadata`
#'   saying so; or `"isolate"` or `"metagenome"` for all samples. See
#'   Details.
#' @param species Column of `metadata` with an isolate's species. Defaults to
#'   `"organism"`.
#' @param source Column of `metadata` with the sample's source. Defaults to
#'   `"isolation_source"`.
#' @param sample_pattern Optional regular expression (Perl-compatible) that
#'   extracts the sample ID from each signature's file path. Files where it
#'   does not match get `sample_id` `NA`, with a warning.
#' @param pattern Regular expression for the signature files when
#'   `signatures` is a directory. Defaults to files ending in `.sig`,
#'   `.sig.gz` or `.zip`.
#'
#' @return A tibble with one row per sketch, holding `sample_id`,
#'   `sample_type`, `species`, `sample_source`, the sketch parameters `k`,
#'   `scaled`, `seed`, `method` and `molecule`, `n_hashes` (after
#'   `min_abundance` and `downsample`), `n_hashes_sketch` (before), `est_bp`
#'   (`n_hashes` x `scaled`, an estimate of the number of distinct k-mers,
#'   which for an isolate approximates its genome size), the list columns
#'   `hashes` and `abundances`, the signature's `md5sum`, `name` and
#'   `filename` (the sequence file it was made from), `sig_file`, and the
#'   `metadata` columns.
#' @seealso [smash_hashes()] for one row per hash, [smash_compare()] to
#'   compare sketches, and [smash_timeline()] and [smash_heatmap()], which
#'   plot the result.
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"))
#' sketches
#'
#' # one sketch setting, without k-mers seen only once
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"),
#'                             k = 51, min_abundance = 2)
#' sketches[, c("sample_id", "sample_type", "sample_source", "k",
#'              "n_hashes_sketch", "n_hashes")]
#'
#' # isolates from a Microbe BioProject: species and source are joined
#' isolates <- smash_aggregate(smash_example("isolates"),
#'                             metadata = smash_example("isolate_runs"),
#'                             k = 51)
#' table(isolates$species, isolates$host_subject_id)
#'
#' \dontrun{
#' # local reads, with sample metadata keyed by specimen ID
#' sketches <- smash_aggregate("data/smash", metadata = "tabs/specimens.csv",
#'                             metadata_id = "specimen_id",
#'                             sample_type = "isolate", species = "maldi_id")
#' }
smash_aggregate <- function(signatures, metadata = NULL,
                            metadata_id = "run_accession", k = NULL,
                            scaled = NULL, seed = NULL, method = NULL,
                            min_abundance = 1, downsample = NULL,
                            sample_type = NULL, species = "organism",
                            source = "isolation_source",
                            sample_pattern = NULL,
                            pattern = "\\.(sig|sig\\.gz|zip)$") {
  check_string(metadata_id, "metadata_id")
  check_string(sample_pattern, "sample_pattern", null_ok = TRUE)
  check_string(sample_type, "sample_type", null_ok = TRUE)
  check_string(species, "species", null_ok = TRUE)
  check_string(source, "source", null_ok = TRUE)
  for (arg in c("k", "scaled", "seed")) {
    x <- get(arg)
    if (!is.null(x) && (!is.numeric(x) || anyNA(x) || length(x) == 0)) {
      stop("`", arg, "` must be NULL or numbers.", call. = FALSE)
    }
  }
  if (!is.null(method) &&
      (!is.character(method) || !all(method %in% c("abund", "noabund")))) {
    stop("`method` must be NULL, \"abund\" or \"noabund\".", call. = FALSE)
  }
  check_number(min_abundance, "min_abundance", min = 1)
  if (!is.null(downsample)) check_number(downsample, "downsample", min = 1)

  out <- read_signatures(signatures, pattern, sample_pattern)
  keep <- (is.null(k) | out$k %in% k) &
    (is.null(scaled) | out$scaled %in% scaled) &
    (is.null(seed) | out$seed %in% seed) &
    (is.null(method) | out$method %in% method)
  if (!any(keep)) {
    stop("No sketches with the requested `k`, `scaled`, `seed` and ",
         "`method`; the signatures have ", describe_sketches(out), ".",
         call. = FALSE)
  }
  out <- out[keep, ]
  key <- c("sample_id", "k", "scaled", "seed", "method", "molecule")
  if (anyDuplicated(out[key])) {
    dup <- out$sample_id[duplicated(out[key])][1]
    stop("Some samples have more than one sketch with the same parameters ",
         "(e.g. ", dup, "). Are two signatures named with the same sample ",
         "ID?", call. = FALSE)
  }

  out$n_hashes_sketch <- lengths(out$hashes)
  if (min_abundance > 1) {
    out <- filter_abundance(out, min_abundance)
  }
  if (!is.null(downsample)) {
    out <- downsample_sketches(out, downsample)
  }
  out$n_hashes <- lengths(out$hashes)
  out$est_bp <- out$n_hashes * out$scaled
  settings <- unique(out[c("k", "scaled", "seed", "method", "molecule")])
  if (nrow(settings) > 1) {
    message("The signatures hold sketches at more than one setting (",
            describe_sketches(out), "). Choose one with `k`, `scaled`, ",
            "`seed` and `method` before comparing or plotting.")
  }

  if (!is.null(metadata)) {
    out <- join_metadata(out, metadata, metadata_id)
  }
  out <- add_target(out, sample_type, species, source)

  first <- c("sample_id", "sample_type", "species", "sample_source", "k",
             "scaled", "seed", "method", "molecule", "n_hashes",
             "n_hashes_sketch", "est_bp", "hashes", "abundances", "md5sum",
             "name", "filename", "sig_file")
  out <- dplyr::relocate(out, dplyr::all_of(first))
  dplyr::arrange(out, .data$sample_id, .data$k, .data$scaled, .data$method)
}

#' One row per sketch and hash
#'
#' Unnests the `hashes` (and `abundances`) list columns of
#' [smash_aggregate()]'s result into a long tibble, with one row per sketch
#' and hash. Every hash is kept in full, as decimal text, so it can be joined
#' to other tables of hashes: for example, to label the hashes of a strain
#' (at k = 51) or species (at k = 31) found in reference genomes or
#' isolates, and then follow them through metagenomes.
#'
#' @param data A data frame from [smash_aggregate()].
#' @param keep Columns of `data` to carry into the result (beside
#'   `sample_id`, `k`, `scaled`, `seed` and `method`), e.g. subject or date.
#' @param min_abundance Drop hashes seen fewer than this many times, in
#'   sketches with abundances. Defaults to 1 (keep all).
#'
#' @return A tibble with one row per sketch and hash: `sample_id`, `k`,
#'   `scaled`, `seed`, `method`, the `keep` columns, `hash` (text) and
#'   `abundance` (`NA` for sketches without abundances).
#' @seealso [smash_aggregate()], and [smash_heatmap()] to plot hashes across
#'   samples.
#' @export
#' @examples
#' sketches <- smash_aggregate(smash_example("signatures"),
#'                             metadata = smash_example("runs"), k = 51)
#' hashes <- smash_hashes(sketches, keep = "host_subject_id")
#' hashes
#'
#' # hashes found in every sample of one subject, and in no other subject
#' per_subject <- unique(hashes[c("host_subject_id", "sample_id")])
#' n_samples <- table(per_subject$host_subject_id)
#' found <- unique(hashes[c("hash", "host_subject_id", "sample_id")])
#' tab <- table(found$hash, found$host_subject_id)
#' private <- rownames(tab)[tab[, "GOL_003"] == n_samples["GOL_003"] &
#'                            rowSums(tab > 0) == 1]
#' length(private)
smash_hashes <- function(data, keep = NULL, min_abundance = 1) {
  check_data(data)
  check_cols(data, c("sample_id", "hashes"))
  check_number(min_abundance, "min_abundance", min = 1)
  if (!is.null(keep) && !is.character(keep)) {
    stop("`keep` must be a character vector of column names.", call. = FALSE)
  }
  check_cols(data, keep)
  if (min_abundance > 1) data <- filter_abundance(data, min_abundance)
  ids <- intersect(c("sample_id", "k", "scaled", "seed", "method"),
                   names(data))
  cols <- unique(c(ids, keep))
  n <- lengths(data$hashes)
  out <- tibble::as_tibble(data[rep(seq_len(nrow(data)), n), cols])
  out$hash <- unlist(data$hashes, use.names = FALSE)
  abund <- if ("abundances" %in% names(data)) data$abundances else
    vector("list", nrow(data))
  out$abundance <- unlist(lapply(seq_len(nrow(data)), function(i) {
    a <- abund[[i]]
    if (is.null(a)) rep(NA_real_, n[i]) else as.numeric(a)
  }), use.names = FALSE)
  out
}

# Internal helpers ---------------------------------------------------------

check_number <- function(x, arg, min = -Inf) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < min) {
    stop("`", arg, "` must be a single number of at least ", min, ".",
         call. = FALSE)
  }
  invisible(x)
}

read_signatures <- function(signatures, pattern, sample_pattern = NULL) {
  if (!is.character(signatures) || length(signatures) == 0 ||
      anyNA(signatures)) {
    stop("`signatures` must be a directory or signature file paths.",
         call. = FALSE)
  }
  files <- if (length(signatures) == 1 && dir.exists(signatures)) {
    list.files(signatures, pattern = pattern, full.names = TRUE)
  } else {
    signatures
  }
  if (length(files) == 0) {
    stop("No signatures matching `pattern` found in ", signatures, ".",
         call. = FALSE)
  }
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) {
    stop("Signature file", if (length(missing) > 1) "s", " not found: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  tabs <- lapply(files, read_sig_file)
  out <- dplyr::bind_rows(tabs)
  if (nrow(out) == 0) {
    stop("No FracMinHash (scaled) sketches found in the signatures.",
         call. = FALSE)
  }
  out$sample_id <- sketch_sample_id(out$sig_file, out$name, sample_pattern)
  out
}

# Read one signature file (.sig, .sig.gz or a sourmash .zip collection) into
# a tibble with one row per FracMinHash sketch.
read_sig_file <- function(file) {
  if (grepl("\\.zip$", file, ignore.case = TRUE)) {
    dir <- tempfile("smash2lab-zip-")
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    inner <- utils::unzip(file, exdir = dir)
    inner <- inner[grepl("\\.sig(\\.gz)?$", inner)]
    out <- dplyr::bind_rows(lapply(inner, read_sig_file))
    if (nrow(out) > 0) out$sig_file <- file
    return(out)
  }
  txt <- read_text(file)
  # Hashes are 64-bit: read the mins (and abundances) as text, not numbers.
  txt <- gsub('"(mins|abundances)"\\s*:\\s*\\[([^]]*)\\]', '"\\1":"\\2"',
              txt, perl = TRUE)
  json <- tryCatch(
    jsonlite::fromJSON(txt, simplifyVector = FALSE, bigint_as_char = TRUE),
    error = function(e) {
      stop(basename(file), " is not a sourmash signature file (",
           conditionMessage(e), ").", call. = FALSE)
    }
  )
  if (!is.null(names(json))) json <- list(json)
  rows <- list()
  skipped <- 0L
  for (sig in json) {
    if (!is.list(sig) || is.null(sig$signatures)) {
      stop(basename(file), " is not a sourmash signature file.",
           call. = FALSE)
    }
    for (mh in sig$signatures) {
      if (!is.null(mh$num) && as.numeric(mh$num) > 0) {
        skipped <- skipped + 1L
        next
      }
      hashes <- split_numbers(mh$mins)
      abund <- if (is.null(mh$abundances)) NULL else
        as_count(split_numbers(mh$abundances))
      if (!is.null(abund) && length(abund) != length(hashes)) {
        stop(basename(file), ": a sketch has ", length(hashes),
             " hashes but ", length(abund), " abundances.", call. = FALSE)
      }
      rows[[length(rows) + 1]] <- tibble::tibble(
        k = as.numeric(mh$ksize),
        scaled = scaled_from_max_hash(mh$max_hash),
        seed = as.numeric(mh$seed %||% 42),
        method = if (is.null(abund)) "noabund" else "abund",
        molecule = as.character(mh$molecule %||% NA_character_),
        hashes = list(hashes),
        abundances = list(abund),
        md5sum = as.character(mh$md5sum %||% NA_character_),
        name = as.character(null_if_empty(sig$name) %||% NA_character_),
        filename = as.character(null_if_empty(sig$filename) %||%
                                  NA_character_),
        sig_file = file
      )
    }
  }
  if (skipped > 0) {
    warning(basename(file), ": ", skipped, " num (not scaled) sketch(es) ",
            "skipped; smash2lab reads FracMinHash (scaled) sketches only.",
            call. = FALSE)
  }
  dplyr::bind_rows(rows)
}

read_text <- function(file) {
  con <- if (grepl("\\.gz$", file, ignore.case = TRUE)) gzfile(file, "rb") else
    file(file, "rb")
  on.exit(close(con), add = TRUE)
  paste(readLines(con, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

null_if_empty <- function(x) {
  if (is.null(x) || length(x) == 0 || identical(x, "")) NULL else x
}

# "1, 2,3" -> c("1", "2", "3"); "" -> character(0)
split_numbers <- function(x) {
  if (is.null(x)) return(character(0))
  x <- gsub("\\s+", "", as.character(x))
  if (!nzchar(x)) return(character(0))
  strsplit(x, ",", fixed = TRUE)[[1]]
}

as_count <- function(x) {
  n <- as.numeric(x)
  if (length(n) > 0 && max(n) < .Machine$integer.max) as.integer(n) else n
}

# Sample ID, from sra2lab file names ("SRR1_k31_scale1000_seed42_abund.sig"),
# else the signature name, else the file name; or by `sample_pattern`.
sketch_sample_id <- function(files, names, sample_pattern = NULL) {
  base <- basename(files)
  rx <- "^(.*)_k[0-9]+_scale[0-9]+_seed[0-9]+_(no)?abund\\.sig(\\.gz)?$"
  id <- ifelse(grepl(rx, base), sub(rx, "\\1", base), names)
  fallback <- sub("\\.(sig|sig\\.gz|zip|json)$", "", base,
                  ignore.case = TRUE)
  id[is.na(id) | !nzchar(id)] <- fallback[is.na(id) | !nzchar(id)]
  if (!is.null(sample_pattern)) {
    id <- regmatches_first(files, sample_pattern, perl = TRUE)
    if (anyNA(id)) {
      warning("`sample_pattern` did not match ", sum(is.na(id)),
              " signature(s); their `sample_id` is NA.", call. = FALSE)
    }
  }
  id
}

describe_sketches <- function(out) {
  s <- unique(out[c("k", "scaled", "seed", "method")])
  s <- s[order(s$k, s$scaled, s$seed, s$method), ]
  paste0("k = ", s$k, ", scaled = ", s$scaled, ", seed = ", s$seed, ", ",
         s$method, collapse = "; ")
}

# Keep hashes with abundance >= min_abundance, in sketches with abundances.
filter_abundance <- function(out, min_abundance) {
  has_abund <- !vapply(out$abundances, is.null, logical(1))
  if (!any(has_abund)) {
    warning("`min_abundance` was ignored: no sketch has abundances ",
            "(method \"noabund\").", call. = FALSE)
    return(out)
  }
  if (!all(has_abund)) {
    warning("`min_abundance` applies only to sketches with abundances; ",
            sum(!has_abund), " \"noabund\" sketch(es) were kept whole.",
            call. = FALSE)
  }
  for (i in which(has_abund)) {
    ok <- out$abundances[[i]] >= min_abundance
    out$hashes[i] <- list(out$hashes[[i]][ok])
    out$abundances[i] <- list(out$abundances[[i]][ok])
  }
  out
}

# Downsample sketches to a larger scaled, keeping hashes below its max_hash.
downsample_sketches <- function(out, scaled) {
  if (any(out$scaled > scaled, na.rm = TRUE)) {
    stop("`downsample` (", scaled, ") must be at least each sketch's ",
         "scaled (up to ", max(out$scaled), "); sketches cannot be ",
         "upsampled.", call. = FALSE)
  }
  limit <- pad_hash(max_hash_for_scaled(scaled))
  for (i in seq_len(nrow(out))) {
    if (out$scaled[i] == scaled) next
    ok <- pad_hash(out$hashes[[i]]) < limit
    out$hashes[i] <- list(out$hashes[[i]][ok])
    if (!is.null(out$abundances[[i]])) {
      out$abundances[i] <- list(out$abundances[[i]][ok])
    }
  }
  out$scaled <- scaled
  out
}

join_metadata <- function(out, metadata, metadata_id) {
  if (is.character(metadata) && length(metadata) == 1) {
    if (!file.exists(metadata)) {
      stop("Metadata file not found: ", metadata, call. = FALSE)
    }
    metadata <- read_table(metadata)
  }
  check_data(metadata, "metadata")
  check_cols(metadata, metadata_id, "metadata")
  metadata <- tibble::as_tibble(metadata)
  metadata[[metadata_id]] <- as.character(metadata[[metadata_id]])
  if (anyDuplicated(metadata[[metadata_id]][!is.na(metadata[[metadata_id]])])) {
    stop("`metadata` has more than one row for some `", metadata_id,
         "` values; it must have one row per sample.", call. = FALSE)
  }
  # Keep the sketch's columns when names clash, except for the join key.
  clash <- setdiff(intersect(names(metadata),
                             c(names(out), target_cols, "n_hashes", "est_bp",
                               "n_hashes_sketch")),
                   metadata_id)
  if (length(clash) > 0) {
    names(metadata)[match(clash, names(metadata))] <-
      paste0(clash, "_metadata")
  }
  if (metadata_id != "sample_id") {
    metadata <- dplyr::rename(metadata, sample_id = dplyr::all_of(metadata_id))
  }
  unmatched <- setdiff(unique(out$sample_id), metadata$sample_id)
  if (length(unmatched) > 0) {
    warning(length(unmatched), " sample(s) have no row in `metadata`: ",
            paste(utils::head(unmatched, 5), collapse = ", "),
            if (length(unmatched) > 5) ", ...", call. = FALSE)
  }
  dplyr::left_join(out, metadata, by = "sample_id")
}

target_cols <- c("sample_type", "species", "sample_source")

# Add sample_type ("isolate" / "metagenome"), species (isolates only) and
# sample_source.
add_target <- function(out, sample_type, species, source) {
  out$sample_type <- detect_sample_type(out, sample_type)
  sp <- if (!is.null(species) && species %in% names(out)) {
    as.character(out[[species]])
  } else {
    rep(NA_character_, nrow(out))
  }
  sp[is.na(out$sample_type) | out$sample_type != "isolate"] <- NA_character_
  out$species <- sp
  out$sample_source <- if (!is.null(source) && source %in% names(out)) {
    as.character(out[[source]])
  } else {
    NA_character_
  }
  out
}

detect_sample_type <- function(out, sample_type) {
  n <- nrow(out)
  if (!is.null(sample_type)) {
    if (sample_type %in% c("isolate", "metagenome")) {
      return(rep(sample_type, n))
    }
    if (!sample_type %in% names(out)) {
      stop("`sample_type` must be \"isolate\", \"metagenome\" or a column ",
           "of `metadata`; column `", sample_type, "` not found.",
           call. = FALSE)
    }
    return(classify_type(out[[sample_type]], keep_other = TRUE))
  }
  type <- rep(NA_character_, n)
  model_col <- intersect(c("BioSampleModel", "biosample_model",
                           "biosamplemodel"), names(out))
  for (col in c(model_col, intersect("library_source", names(out)))) {
    todo <- is.na(type)
    type[todo] <- classify_type(out[[col]][todo])
  }
  if ("organism" %in% names(out)) {
    todo <- is.na(type) & grepl("metagenome\\s*$", out$organism,
                                ignore.case = TRUE)
    type[todo] <- "metagenome"
  }
  type
}

# BioSample packages, library sources or free text -> "isolate" /
# "metagenome" (NA otherwise, or the value itself with keep_other).
classify_type <- function(x, keep_other = FALSE) {
  x <- as.character(x)
  out <- ifelse(
    grepl("metagenom", x, ignore.case = TRUE), "metagenome",
    ifelse(grepl("^(microbe|isolate|genomic|bacterial cell iso)",
                 trimws(x), ignore.case = TRUE),
           "isolate", if (keep_other) x else NA_character_)
  )
  out[is.na(x)] <- NA_character_
  out
}
