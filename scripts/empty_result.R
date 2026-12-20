# Explicit legitimate-empty-result markers for the enrichment workflow.
# A zero-byte result is accepted downstream only when this sidecar exists;
# a bare zero-byte file can be a truncated/failed write and must fail closed.

EMPTY_MARKER_SUFFIX <- ".empty"
EMPTY_MARKER_HEADER <- "oxo-flow-enrichment: legitimate empty result"

empty_marker_path <- function(path) {
  paste0(path, EMPTY_MARKER_SUFFIX)
}

clear_output_and_marker <- function(path) {
  unlink(c(path, empty_marker_path(path)))
  invisible(path)
}

write_empty_result <- function(path, reason = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  file.create(path)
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
  if (file.info(path)$size == 0L) {
    if (!has_legitimate_empty_marker(path)) {
      stop(sprintf(
        "%s '%s' is zero bytes without a legitimate-empty marker (%s); possible truncated/failed write",
        label, path, empty_marker_path(path)))
    }
    return(FALSE)
  }
  TRUE
}
