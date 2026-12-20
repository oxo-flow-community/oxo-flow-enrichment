# Explicit legitimate-empty-result markers for the enrichment workflow.
# A zero-byte OR header-only (zero-row) result is accepted downstream only
# when this sidecar exists; an unmarked zero-byte/zero-row file can be a
# truncated/failed write and must fail closed.

EMPTY_MARKER_SUFFIX <- ".empty"
EMPTY_MARKER_HEADER <- "oxo-flow-enrichment: legitimate empty result"

empty_marker_path <- function(path) {
  paste0(path, EMPTY_MARKER_SUFFIX)
}

clear_output_and_marker <- function(path) {
  unlink(c(path, empty_marker_path(path)))
  invisible(path)
}

write_empty_marker <- function(path, reason = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  marker <- empty_marker_path(path)
  tmp <- paste0(marker, ".tmp-", Sys.getpid())
  lines <- EMPTY_MARKER_HEADER
  if (nzchar(reason)) {
    lines <- c(lines, paste0("reason: ", reason))
  }
  writeLines(lines, tmp)
  if (!file.rename(tmp, marker)) {
    unlink(tmp)
    stop(sprintf("failed to write empty-result marker '%s'", marker))
  }
  invisible(path)
}

write_empty_result <- function(path, reason = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  file.create(path)
  write_empty_marker(path, reason)
  invisible(path)
}

write_table_result <- function(frame, path, reason = "", row.names = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  data.table::fwrite(as.data.frame(frame), file = tmp, row.names = row.names)
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    stop(sprintf("failed to atomically publish table '%s'", path))
  }
  if (nrow(frame) == 0L) {
    write_empty_marker(path, reason)
  } else {
    unlink(empty_marker_path(path))
  }
  invisible(path)
}

write_lines_result <- function(lines, path, reason = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  writeLines(lines, tmp)
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    stop(sprintf("failed to atomically publish text result '%s'", path))
  }
  if (length(lines) == 0L) {
    write_empty_marker(path, reason)
  } else {
    unlink(empty_marker_path(path))
  }
  invisible(path)
}

has_legitimate_empty_marker <- function(path) {
  marker <- empty_marker_path(path)
  if (!file.exists(marker)) {
    return(FALSE)
  }
  lines <- tryCatch(readLines(marker, warn = FALSE),
                    error = function(e) character(0))
  length(lines) >= 1L && identical(lines[[1]], EMPTY_MARKER_HEADER)
}

validate_input_result <- function(path, label = "result") {
  if (!file.exists(path)) {
    stop(sprintf("%s '%s' does not exist", label, path))
  }
  if (has_legitimate_empty_marker(path)) {
    return(FALSE)
  }
  if (file.info(path)$size == 0L) {
    stop(sprintf(
      "%s '%s' is zero bytes without a legitimate-empty marker (%s); possible truncated/failed write",
      label, path, empty_marker_path(path)))
  }
  TRUE
}
