"""Output helpers shared by the enrichment scripts.

Every result-producing rule writes its declared output atomically, and
zero-result paths write a zero-byte output PLUS an explicit sidecar marker
(``<output>.empty``) containing the reason.  Downstream consumers accept an
empty file only when that marker is present, so a truncated/failed write
(zero bytes without a marker) fails closed instead of being mistaken for a
legitimate zero-result sample.  Non-empty writes remove any stale marker.
"""
import os
import tempfile

EMPTY_MARKER_SUFFIX = ".empty"
EMPTY_MARKER_HEADER = "oxo-flow-enrichment: legitimate empty result"


def marker_path(path):
    return path + EMPTY_MARKER_SUFFIX


def _file_mode(path):
    """Preserve an existing output's mode; otherwise match the process umask."""
    try:
        return os.stat(path).st_mode & 0o777
    except OSError:
        umask = os.umask(0)
        os.umask(umask)
        return 0o666 & ~umask


def _remove(path):
    try:
        os.unlink(path)
    except OSError:
        pass


def _atomic_write_text(path, writer, clear_marker=True):
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    mode = _file_mode(path)
    fd, tmp_path = tempfile.mkstemp(prefix=".tmp-", dir=directory)
    os.close(fd)
    try:
        writer(tmp_path)
        os.chmod(tmp_path, mode)
        os.replace(tmp_path, path)
        if clear_marker:
            _remove(marker_path(path))
    except Exception:
        if os.path.exists(tmp_path):
            _remove(tmp_path)
        raise


def atomic_write_text(path, writer):
    """Call writer(tmp_path) in the destination directory, then os.replace()."""
    _atomic_write_text(path, writer, clear_marker=True)


def atomic_write_csv(path, frame, index=True):
    """Write a pandas DataFrame atomically to CSV (and clear any empty marker)."""
    atomic_write_text(path, lambda tmp: frame.to_csv(tmp, index=index))


def _truncate(path):
    with open(path, "w"):
        pass


def clear_output(path):
    """Remove a stale output and its empty-result marker before a rerun."""
    _remove(path)
    _remove(marker_path(path))


def write_empty_output(path, reason=""):
    """Atomically write a legitimate zero-byte result plus its marker.

    The marker distinguishes an intentional zero-result exit from a truncated
    or failed write.  Any previous non-empty rows/marker are replaced.
    """
    _atomic_write_text(path, _truncate, clear_marker=True)
    text = EMPTY_MARKER_HEADER + "\n"
    if reason:
        text += "reason: %s\n" % reason

    def writer(tmp):
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write(text)

    _atomic_write_text(marker_path(path), writer, clear_marker=False)


def has_empty_marker(path):
    """True only when path has the explicit legitimate-empty sidecar."""
    try:
        with open(marker_path(path), encoding="utf-8") as fh:
            first = fh.readline().rstrip("\n")
    except OSError:
        return False
    return first == EMPTY_MARKER_HEADER


def validate_result_input(path, label="result"):
    """Return True for data, False for a marked legitimate-empty file.

    Raises ValueError for a zero-byte file WITHOUT the sidecar marker (the
    signature of a truncated/failed writer) or for a missing file.
    """
    if not os.path.isfile(path):
        raise ValueError("%s '%s' does not exist" % (label, path))
    if os.path.getsize(path) == 0:
        if has_empty_marker(path):
            return False
        raise ValueError(
            "%s '%s' is zero bytes without a legitimate-empty marker (%s); "
            "possible truncated/failed write" % (label, path, marker_path(path)))
    return True
