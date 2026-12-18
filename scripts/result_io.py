"""Output helpers shared by the enrichment scripts.

Every result-producing rule writes its declared output atomically, and
zero-result paths replace any previous file with an empty one so stale rows
from an earlier run can never survive a rerun.
"""
import os
import tempfile


def _file_mode(path):
    """Preserve an existing output's mode; otherwise match the process umask."""
    try:
        return os.stat(path).st_mode & 0o777
    except OSError:
        umask = os.umask(0)
        os.umask(umask)
        return 0o666 & ~umask


def atomic_write_text(path, writer):
    """Call writer(tmp_path) in the destination directory, then os.replace()."""
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    mode = _file_mode(path)
    fd, tmp_path = tempfile.mkstemp(prefix=".tmp-", dir=directory)
    os.close(fd)
    try:
        writer(tmp_path)
        os.chmod(tmp_path, mode)
        os.replace(tmp_path, path)
    except Exception:
        if os.path.exists(tmp_path):
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
        raise


def atomic_write_csv(path, frame, index=True):
    """Write a pandas DataFrame atomically to CSV."""
    atomic_write_text(path, lambda tmp: frame.to_csv(tmp, index=index))


def _truncate(path):
    with open(path, "w"):
        pass


def write_empty_output(path):
    """Atomically replace path with an empty file (clears stale zero-run data)."""
    atomic_write_text(path, _truncate)
