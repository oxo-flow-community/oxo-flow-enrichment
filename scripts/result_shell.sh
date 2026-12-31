#!/usr/bin/env bash
# Fail-closed shell helpers shared by the optional motif-enrichment rules.
# Source from a rule shell after `set -euo pipefail`:
#
#   . scripts/result_shell.sh
#   tmp=$(mktemp -d "${TMPDIR:-/tmp}/<rule>.<instance>.XXXXXX")
#   cleanup() { rm -rf "$tmp"; }
#   trap cleanup EXIT
#
# The caller creates output parent directories before canonical path checks,
# guards every input against the declared outputs, clears only the declared
# outputs (shape-safe for files, directories and symlinks), and validates
# published outputs with the same legitimate-empty marker contract used by
# scripts/result_io.py and scripts/empty_result.R.

EMPTY_MARKER_HEADER="oxo-flow-enrichment: legitimate empty result"

# Canonicalize a path without requiring python in the tool environment.
# Symlinks (including relative targets and symlinked parents) are resolved with
# a bounded loop; a not-yet-created path is resolved through its parent.
stage_canonical() {
    local p="$1" target dir n=0
    while [ -L "$p" ] && [ "$n" -lt 40 ]; do
        target=$(readlink "$p") || return 1
        case "$target" in
            /*) p="$target" ;;
            *) p="$(dirname "$p")/$target" ;;
        esac
        n=$((n + 1))
    done
    if [ -L "$p" ]; then
        echo "ERROR: cannot resolve path '$1' (symlink loop or more than 40 hops)" >&2
        return 1
    fi
    if [ -d "$p" ]; then
        (cd "$p" && pwd -P)
    else
        dir=$(dirname "$p")
        [ -d "$dir" ] || return 1
        printf '%s/%s\n' "$(cd "$dir" && pwd -P)" "$(basename "$p")"
    fi
}

# Remove one path without following a symlink into its target. Handles regular
# files, symlinks (including dangling links) and directories.
remove_path_shape_safe() {
    local p="$1"
    if [ -L "$p" ]; then
        rm -f "$p"
    elif [ -d "$p" ]; then
        rm -rf "$p"
    elif [ -e "$p" ]; then
        rm -f "$p"
    fi
}

# Rule-scoped stale-output cleanup: remove only the declared output path and
# its legitimate-empty sidecar marker, shape-safely.
clear_declared_output() {
    local p="$1"
    remove_path_shape_safe "$p"
    remove_path_shape_safe "${p}.empty"
}

# Fail closed if an input path equals or lies inside any declared output path
# (or if a declared output lies inside an input directory). Must run before
# clearing stale outputs so a misconfigured input can never be deleted.
guard_input_inside_output() {
    local input="$1"
    shift
    local input_can out out_can
    input_can=$(stage_canonical "$input") || {
        echo "ERROR: cannot resolve input path '$input' for output-ownership guard" >&2
        return 1
    }
    for out in "$@"; do
        out_can=$(stage_canonical "$out") || {
            echo "ERROR: cannot resolve declared output path '$out' for output-ownership guard" >&2
            return 1
        }
        case "$input_can" in
            "$out_can"|"$out_can"/*)
                echo "ERROR: input '$input' lies inside declared output path '$out'; refusing to clear outputs" >&2
                return 1
                ;;
        esac
        if [ -d "$input_can" ]; then
            case "$out_can" in
                "$input_can"|"$input_can"/*)
                    echo "ERROR: declared output path '$out' lies inside input directory '$input'; refusing to clear outputs" >&2
                    return 1
                    ;;
            esac
        fi
    done
    return 0
}

# Atomically publish one staged file into its declared output path. The copy
# goes to a uniquely named temporary file in the destination directory first,
# so a directory-shaped stale output can never nest the new file inside it and
# a failed copy leaves the previous state untouched. The source is checked by
# the caller (or by the require-nonempty validation below).
publish_staged_file() {
    local src="$1" dest="$2" dir base tmp
    if [ ! -f "$src" ]; then
        echo "ERROR: staged output '$src' is missing or not a regular file" >&2
        return 1
    fi
    if [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then
        echo "ERROR: destination '$dest' exists and is not a regular file; refusing to publish" >&2
        return 1
    fi
    dir=$(dirname "$dest")
    base=$(basename "$dest")
    mkdir -p "$dir" || return 1
    tmp=$(mktemp "$dir/.${base}.publish.XXXXXX") || return 1
    if ! cp -f "$src" "$tmp"; then
        rm -f "$tmp"
        echo "ERROR: failed to stage '$src' for '$dest'" >&2
        return 1
    fi
    if ! chmod 0644 "$tmp"; then
        rm -f "$tmp"
        echo "ERROR: failed to set permissions on staged output for '$dest'" >&2
        return 1
    fi
    # Re-check immediately before the rename: mv into a directory would move
    # the temporary file inside it and still return 0.
    if [ -d "$dest" ] || { [ -e "$dest" ] && [ ! -f "$dest" ]; }; then
        rm -f "$tmp"
        echo "ERROR: destination '$dest' became a non-regular path before publish" >&2
        return 1
    fi
    if ! mv -f "$tmp" "$dest"; then
        rm -f "$tmp"
        echo "ERROR: failed to publish staged output '$src' to '$dest'" >&2
        return 1
    fi
}

# Fail-closed output validation. A non-empty output passes. A zero-byte output
# passes only when require_nonempty is not "1" and the producer wrote the
# legitimate-empty sidecar marker with the expected header. Missing/non-regular
# outputs always fail.
validate_declared_output() {
    local p="$1" require_nonempty="${2:-0}" marker first
    if [ ! -f "$p" ]; then
        echo "ERROR: declared output '$p' is missing or not a regular file" >&2
        return 1
    fi
    if [ -s "$p" ]; then
        return 0
    fi
    if [ "$require_nonempty" = "1" ]; then
        echo "ERROR: declared output '$p' is empty (non-empty output required)" >&2
        return 1
    fi
    marker="${p}.empty"
    if [ ! -f "$marker" ]; then
        echo "ERROR: declared output '$p' is zero bytes without a legitimate-empty marker ($marker)" >&2
        return 1
    fi
    first=$(head -n 1 "$marker")
    if [ "$first" != "$EMPTY_MARKER_HEADER" ]; then
        echo "ERROR: legitimate-empty marker '$marker' has an invalid header" >&2
        return 1
    fi
    return 0
}
