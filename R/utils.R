# Internal helpers -----------------------------------------------------------


check_data <- function(data, arg = "data") {
  if (!is.data.frame(data)) {
    stop("`", arg, "` must be a data frame.", call. = FALSE)
  }
  invisible(data)
}

check_cols <- function(data, cols, arg = "data") {
  cols <- cols[!vapply(cols, is.null, logical(1))]
  cols <- unlist(cols)
  missing <- setdiff(cols, names(data))
  if (length(missing) > 0) {
    stop("Column", if (length(missing) > 1) "s", " not found in `", arg,
         "`: ", paste0("`", missing, "`", collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(cols)
}

check_string <- function(x, arg, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is.character(x) || length(x) != 1 || is.na(x) || !nzchar(x)) {
    stop("`", arg, "` must be a single string", if (null_ok) " or NULL",
         ".", call. = FALSE)
  }
  invisible(x)
}

check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", arg, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

# Read a delimited table: .csv(.gz) as CSV, anything else as TSV.
read_table <- function(path, ...) {
  if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
    readr::read_csv(path, show_col_types = FALSE, progress = FALSE, ...)
  } else {
    readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, ...)
  }
}

# Coerce dates given as Date, POSIXt or character (ISO 8601, YYYY/MM/DD or
# MM/DD/YYYY) to Date. Values that cannot be parsed become NA.
as_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) {
    stop("Numeric dates are ambiguous; convert them to Date first ",
         "(for Excel serial dates, janitor::excel_numeric_to_date()).",
         call. = FALSE)
  }
  x <- trimws(as.character(x))
  out <- rep(as.Date(NA), length(x))
  for (fmt in c("%Y-%m-%d", "%Y/%m/%d", "%m/%d/%Y")) {
    todo <- is.na(out) & !is.na(x)
    if (!any(todo)) break
    ok <- grepl(switch(fmt,
      "%Y-%m-%d" = "^\\d{4}-\\d{1,2}-\\d{1,2}",
      "%Y/%m/%d" = "^\\d{4}/\\d{1,2}/\\d{1,2}",
      "%m/%d/%Y" = "^\\d{1,2}/\\d{1,2}/\\d{4}"
    ), x)
    todo <- todo & ok
    out[todo] <- as.Date(substr(x[todo], 1, 10), format = fmt)
  }
  out
}



# Wide samples x features matrix from long data, zeros where a feature was
# not detected.
long_to_matrix <- function(data, sample, feature, value) {
  samples <- unique(as.character(data[[sample]]))
  features <- unique(as.character(data[[feature]]))
  m <- matrix(0, nrow = length(samples), ncol = length(features),
              dimnames = list(samples, features))
  agg <- stats::aggregate(
    data[[value]],
    by = list(s = as.character(data[[sample]]),
              f = as.character(data[[feature]])),
    FUN = sum, na.rm = TRUE
  )
  m[cbind(agg$s, agg$f)] <- agg$x
  m
}

# "collection_date" -> "Collection date"
pretty_name <- function(x) {
  x <- gsub("_+", " ", x)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

# Markdown-escaped text in italics, for ggtext labels.
md_italic <- function(x) paste0("*", x, "*")

# First match of `pattern` in each element of `x`, NA where there is none.
regmatches_first <- function(x, pattern, perl = FALSE) {
  m <- regexpr(pattern, x, perl = perl)
  out <- rep(NA_character_, length(x))
  out[!is.na(m) & m > 0] <- regmatches(x, m)
  out
}


# A column argument that may be left at its default when the column is
# absent: returns `col` if it is in `data`, NULL if it is the (missing)
# default, and stops if the user named a missing column.
optional_col <- function(data, col, default, arg) {
  if (is.null(col)) return(NULL)
  check_string(col, arg)
  if (col %in% names(data)) return(col)
  if (identical(col, default)) return(NULL)
  stop("Column `", col, "` (`", arg, "`) not found in `data`.", call. = FALSE)
}

# Hashes are unsigned 64-bit integers, kept as decimal text so they are
# exact. Zero-padded to 20 digits, they sort and compare as numbers.
pad_hash <- function(x) {
  x <- as.character(x)
  n <- nchar(x)
  paste0(strrep("0", pmax(0L, 20L - n)), x)
}

# The largest hash kept in a FracMinHash sketch at `scaled`, as sourmash
# computes it (round(2^64 / scaled), in double precision), as text.
max_hash_for_scaled <- function(scaled) {
  sprintf("%.0f", round(2^64 / scaled))
}

# `scaled` from a sketch's `max_hash` (text or number).
scaled_from_max_hash <- function(max_hash) {
  mh <- suppressWarnings(as.numeric(max_hash))
  out <- round(2^64 / mh)
  out[is.na(mh) | mh == 0] <- NA_real_
  out
}
