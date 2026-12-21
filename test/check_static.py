#!/usr/bin/env python3
"""Offline static checks for the oxo-flow-enrichment port.

Run from anywhere: python3 test/check_static.py
Covers: README/metadata claims and static-block docs, config mirror drift,
fixture hygiene, pycisTarget/RcisTarget fail-closed semantics, and env pins.
No third-party packages, no network, Python 3.6+.
"""
import ast
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ERRORS = []


def err(msg):
    ERRORS.append(msg)
    print("FAIL: %s" % msg)


def check(cond, msg):
    if not cond:
        err(msg)
    return cond


def text(rel):
    return (ROOT / rel).read_text(encoding="utf-8")


def strip_comment(line):
    """Remove a # comment outside single/double quotes."""
    out = []
    quote = None
    escaped = False
    for ch in line:
        if escaped:
            out.append(ch)
            escaped = False
            continue
        if ch == "\\" and quote == '"':
            out.append(ch)
            escaped = True
            continue
        if quote:
            out.append(ch)
            if ch == quote:
                quote = None
            continue
        if ch in ("'", '"'):
            quote = ch
            out.append(ch)
        elif ch == "#":
            break
        else:
            out.append(ch)
    return "".join(out).strip()


def parse_scalar(raw):
    raw = raw.strip()
    if not raw:
        return ""
    if raw[0] in "'\"[(":
        try:
            return ast.literal_eval(raw)
        except (ValueError, SyntaxError):
            pass
    if raw in ("true", "false"):
        return raw == "true"
    if re.match(r"^[+-]?\d+$", raw):
        return int(raw)
    if re.match(r"^[+-]?(\d+\.\d*|\.\d+)([eE][+-]?\d+)?$", raw):
        return float(raw)
    return raw


def parse_oxoflow_config(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    in_config = False
    out = {}
    for raw in lines:
        line = raw.strip()
        if not in_config:
            if line == "[config]":
                in_config = True
            continue
        if line.startswith("[") and line.endswith("]"):
            break
        clean = strip_comment(raw)
        if not clean or clean.startswith("#"):
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.*)$", clean)
        if not m:
            err("unparseable line in main.oxoflow [config]: %r" % raw)
            continue
        out[m.group(1)] = parse_scalar(m.group(2))
    return out


def parse_config_yaml(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    out = {}
    list_key = None
    for raw in lines:
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if raw[0].isspace():
            if list_key is not None:
                clean = strip_comment(raw).strip()
                if clean.startswith("- "):
                    out[list_key].append(parse_scalar(clean[2:]))
            continue
        clean = strip_comment(raw)
        if not clean:
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(.*)$", clean)
        if not m:
            err("unparseable line in config/config.yaml: %r" % raw)
            continue
        key = m.group(1)
        list_key = None
        rest = m.group(2).strip()
        if rest == "":
            out[key] = []
            list_key = key
        else:
            out[key] = parse_scalar(rest)
    return out


def check_config_mirror():
    main_cfg = parse_oxoflow_config(ROOT / "main.oxoflow")
    mirror = parse_config_yaml(ROOT / "config" / "config.yaml")
    check(len(main_cfg) >= 50, "too few [config] keys parsed from main.oxoflow")
    only_main = sorted(set(main_cfg) - set(mirror))
    only_mirror = sorted(set(mirror) - set(main_cfg))
    check(not only_main, "config/config.yaml missing keys: %s" % only_main)
    check(not only_mirror, "config/config.yaml extra keys not in main.oxoflow: %s" % only_mirror)
    for k in sorted(set(main_cfg) & set(mirror)):
        if type(main_cfg[k]) is not type(mirror[k]) or main_cfg[k] != mirror[k]:
            err("config mirror drift for %s: main.oxoflow=%r (%s) vs config.yaml=%r (%s)" % (
                k, main_cfg[k], type(main_cfg[k]).__name__,
                mirror[k], type(mirror[k]).__name__))
    return main_cfg


MOTIF_BRANCHES = (("pycisTarget", "pycistarget"), ("RcisTarget", "rcistarget"))
_OPTIONAL_RE = re.compile(r"\boptional\b")
_NEGATED_OPTIONAL_RE = re.compile(r"\bnot\s+optional\b|\bnon[- ]?optional\b")
_DISABLED_BY_DEFAULT_RE = re.compile(r"\b(?:disabled|off|skipped)\s+by\s+default\b")
_NEGATED_DISABLED_RE = re.compile(
    r"\b(?:not|never)\s+(?:be\s+)?(?:disabled|off|skipped)\s+by\s+default\b")
_ENABLED_BY_DEFAULT_RE = re.compile(r"\b(?:enabled|on)\s+by\s+default\b")
_NEGATED_LIVE_RE = re.compile(
    r"\bneither\b[^.;]*\blive[- ]verified\b"
    r"|\b(?:not|never)\s+(?:been\s+)?(?:end-to-end\s+)?live[- ]verified\b"
    r"|\bnot\s+covered\s+by\s+the\s+(?:default\s+)?live[- ]verified\s+path\b"
    r"|\boutside\s+the\s+(?:default\s+)?live[- ]verified\s+path\b")
_POSITIVE_LIVE_RE = re.compile(
    r"\b(?:is|are|has been|have been)\s+(?:end-to-end\s+)?live[- ]verified\b")


def _has_positive_live_claim(lower):
    """True when a sentence claims a branch is live-verified (not negated)."""
    for match in _POSITIVE_LIVE_RE.finditer(lower):
        prefix = lower[:match.start()]
        if not re.search(r"\b(?:not|never|neither|no longer)\s+"
                         r"(?:[a-z][a-z-]*\s+){0,3}$", prefix):
            return True
    return False


def _branch_disclosure_issues(blob, label):
    """Return claim problems binding one motif branch to its disclosure."""
    needle = label.lower()
    sentences = [
        s for s in re.split(r"(?<=[.!?])\s+", " ".join(blob.split()))
        if needle in s.lower()
    ]
    if not sentences:
        return ["must name %s in the disclosure sentence" % label]
    best = None
    for sentence in sentences:
        low = sentence.lower()
        issues = []
        if _NEGATED_OPTIONAL_RE.search(low):
            issues.append("must not say %s is not optional" % label)
        elif not _OPTIONAL_RE.search(low):
            issues.append("must say %s is optional" % label)
        if _NEGATED_DISABLED_RE.search(low):
            issues.append("must not negate that %s is disabled by default" % label)
        elif _ENABLED_BY_DEFAULT_RE.search(low):
            issues.append("must not say %s is enabled by default" % label)
        if (not _DISABLED_BY_DEFAULT_RE.search(low)
                or _NEGATED_DISABLED_RE.search(low)):
            issues.append("must say %s is disabled by default" % label)
        if _has_positive_live_claim(low):
            issues.append("must not say %s is live-verified" % label)
        if not _NEGATED_LIVE_RE.search(low):
            issues.append("must say %s is not end-to-end live-verified" % label)
        if not issues:
            return []
        if best is None or len(issues) < len(best):
            best = issues
    return best


def _readme_bullet_span(readme, marker):
    """Return the line span of one top-level README bullet (heading + indented continuation)."""
    lines = readme.splitlines()
    for i, line in enumerate(lines):
        if line.lower().startswith(marker.lower()):
            end = i + 1
            while end < len(lines):
                nxt = lines[end]
                if not nxt.strip() or not nxt[0].isspace():
                    break
                end += 1
            return i, end
    return None


def _readme_bullet_block(readme, marker):
    span = _readme_bullet_span(readme, marker)
    if span is None:
        return None
    lines = readme.splitlines()
    return "\n".join(lines[span[0]:span[1]])


def _with_readme_bullet(readme, marker, transform):
    span = _readme_bullet_span(readme, marker)
    if span is None:
        return None
    lines = readme.splitlines()
    block = "\n".join(lines[span[0]:span[1]])
    transformed = transform(block)
    return "\n".join(lines[:span[0]] + transformed.splitlines() + lines[span[1]:])


def _replace_disclosure_sentence(blob, new_sentence):
    """Replace the sentence carrying both 'disabled by default' and live-verified caveats."""
    parts = re.split(r"(?<=[.!?])\s+", blob)
    for i, part in enumerate(parts):
        low = part.lower()
        if "disabled by default" in low and ("live-verified" in low or "live verified" in low):
            parts[i] = new_sentence
            return " ".join(parts)
    return None


def motif_disclosure_problems(meta, readme):
    """Return disclosure violations for the two optional motif branches."""
    problems = []
    desc = meta.get("description", "")
    for label, _ in MOTIF_BRANCHES:
        for issue in _branch_disclosure_issues(desc, label):
            problems.append("metadata description %s disclosure: %s" % (label, issue))
    reqs = meta.get("installation", {}).get("requirements", [])
    for label, prefix in (("pycisTarget", "pycisTarget cisTarget rankings"),
                          ("RcisTarget", "RcisTarget gene-motif rankings")):
        matches = [r for r in reqs if r.startswith(prefix)]
        if not matches:
            problems.append("metadata requirements missing %s entry" % label)
            continue
        issues = min((_branch_disclosure_issues(r, label) for r in matches), key=len)
        for issue in issues:
            problems.append("metadata requirements %s entry: %s" % (label, issue))
    for label, marker in (("pycisTarget", "- **pycisTarget (user-provided)**"),
                          ("RcisTarget", "- **RcisTarget (user-provided)**")):
        block = _readme_bullet_block(readme, marker)
        if block is None:
            problems.append("README missing %s bullet" % label)
            continue
        for issue in _branch_disclosure_issues(block, label):
            problems.append("README %s bullet disclosure: %s" % (label, issue))
    return problems


def check_docs(main_cfg):
    readme = text("README.md")
    lower = readme.lower()
    meta = json.loads(text("metadata.json"))
    desc = meta.get("description", "")
    desc_l = desc.lower()

    check("run a complete region set and gene set enrichment analysis on your own data" not in lower,
          "README still advertises running on your own data without the static-block caveat")
    check("on your own data" not in desc_l,
          "metadata description still advertises running on your own data without the static-block caveat")
    check("static block" in desc_l, "metadata description must state the static-block scope")
    check("corces demo" in desc_l, "metadata description must name the bundled demo dataset")
    check("annotation.csv" in desc_l and "not read" in desc_l,
          "metadata description must say annotation.csv is not read to build the DAG")
    check(meta.get("rating") == "live-verified", "metadata rating changed unexpectedly")

    check("## adapting to your own data (static blocks)" in lower,
          "README missing the static-block adaptation section")
    check("deviations from upstream" in lower,
          "README missing the Deviations from upstream section")
    for phrase in (
        "config/annotation.csv",
        "does not drive the dag",
        "modules/aggregate.oxoflow",
        "modules/visualize.oxoflow",
        "modules/databases.oxoflow",
        "fail-closed",
        "error-tolerance wrapper",
        "static blocks",
    ):
        check(phrase in lower, "README missing required scope/deviation wording: %r" % phrase)
    check("test/fixtures" not in lower, "README still points at removed test/fixtures path")
    check("test/data" in lower and "test/resources" in lower,
          "README must point at test/data and test/resources")
    check("600regions_test.regions_vs_motifs.rankings.feather" in readme
          and "89_motifs_test.tbl" in readme,
          "README must document the optional pycisTarget sample files")
    problems = motif_disclosure_problems(meta, readme)
    check(not problems, "optional motif branch disclosure: %s" % "; ".join(problems))
    # Mutation self-tests: semantic per-branch sensitivity, not exact phrases.
    import copy as _copy
    desc = meta["description"]
    pre_fix = _replace_disclosure_sentence(
        desc, "The optional pycisTarget branch is disabled by default and "
              "not end-to-end live-verified.")
    check(pre_fix is not None,
          "mutation setup: description disclosure sentence not found")
    if pre_fix is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = pre_fix
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "RcisTarget" in p for p in probs),
              "mutation: pre-fix pycisTarget-only description not caught for RcisTarget")
        check(not any("metadata description" in p and "pycisTarget" in p for p in probs),
              "mutation: pre-fix description falsely flags pycisTarget")
    partial = _replace_disclosure_sentence(
        desc, "The optional pycisTarget branch and its bundled sample database are "
              "disabled by default and neither is end-to-end live-verified; the "
              "live-verified default path covers LOLA, GREAT and GSEApy ORA/preranked.")
    check(partial is not None,
          "mutation setup: partial-regression sentence could not be built")
    if partial is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = partial
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "RcisTarget" in p for p in probs),
              "mutation: pycisTarget-only caveat + stray 'neither' not caught for RcisTarget")
        check(not any("metadata description" in p and "pycisTarget" in p for p in probs),
              "mutation: partial regression falsely flags pycisTarget")
    rci_only = _replace_disclosure_sentence(
        desc, "The optional RcisTarget branch is disabled by default and not "
              "end-to-end live-verified; the live-verified default path covers "
              "LOLA, GREAT and GSEApy ORA/preranked.")
    check(rci_only is not None,
          "mutation setup: RcisTarget-only sentence could not be built")
    if rci_only is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = rci_only
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "pycisTarget" in p for p in probs),
              "mutation: single-branch pycisTarget description omission not caught")
        check(not any("metadata description" in p and "RcisTarget" in p for p in probs),
              "mutation: RcisTarget-only description falsely flags RcisTarget")
    no_optional = _replace_disclosure_sentence(
        desc, "The pycisTarget and RcisTarget motif branches are disabled by default "
              "(their user-provided database/annotation paths are empty) and neither is "
              "end-to-end live-verified; the live-verified default path covers LOLA, "
              "GREAT and GSEApy ORA/preranked.")
    check(no_optional is not None,
          "mutation setup: dropping optional description sentence could not be built")
    if no_optional is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = no_optional
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "optional" in p for p in probs),
              "mutation: dropping 'optional' from description not caught")
    enabled_desc = _replace_disclosure_sentence(
        desc, "The optional motif branches — pycisTarget and RcisTarget — are enabled "
              "by default (their user-provided database/annotation paths are empty) and "
              "neither is end-to-end live-verified; the live-verified default path "
              "covers LOLA, GREAT and GSEApy ORA/preranked.")
    check(enabled_desc is not None,
          "mutation setup: enabled-by-default description sentence could not be built")
    if enabled_desc is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = enabled_desc
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "enabled by default" in p for p in probs),
              "mutation: description 'enabled by default' false claim not caught")
    neg_disabled = _replace_disclosure_sentence(
        desc, "The optional motif branches — pycisTarget and RcisTarget — are not "
              "disabled by default (their user-provided database/annotation paths are "
              "empty) and neither is end-to-end live-verified; the live-verified default "
              "path covers LOLA, GREAT and GSEApy ORA/preranked.")
    check(neg_disabled is not None,
          "mutation setup: negated disabled-by-default description sentence not built")
    if neg_disabled is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = neg_disabled
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "disabled by default" in p for p in probs),
              "mutation: description 'not disabled by default' not caught")
    live_claim = _replace_disclosure_sentence(
        desc, "The optional motif branches — pycisTarget and RcisTarget — are disabled "
              "by default (their user-provided database/annotation paths are empty) and "
              "both are end-to-end live-verified; the live-verified default path covers "
              "LOLA, GREAT and GSEApy ORA/preranked.")
    check(live_claim is not None,
          "mutation setup: live-verified false-claim description sentence not built")
    if live_claim is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = live_claim
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata description" in p and "live-verified" in p for p in probs),
              "mutation: description live-verified false claim not caught")
    indiv = _replace_disclosure_sentence(
        desc, "The pycisTarget branch is optional, disabled by default, and not "
              "end-to-end live-verified. The RcisTarget branch is optional, disabled "
              "by default, and not end-to-end live-verified.")
    check(indiv is not None and indiv != desc,
          "mutation setup: per-branch description rewording not built")
    if indiv is not None:
        mutated = _copy.deepcopy(meta)
        mutated["description"] = indiv
        probs = motif_disclosure_problems(mutated, readme)
        check(not probs,
              "clearer per-branch description rewording rejected: %s" % "; ".join(probs))

    for label, prefix in (("pycisTarget", "pycisTarget cisTarget rankings"),
                          ("RcisTarget", "RcisTarget gene-motif rankings")):
        reqs = _copy.deepcopy(meta["installation"]["requirements"])
        changed = False
        for i, r in enumerate(reqs):
            if r.startswith(prefix):
                nr = re.sub(r"\bdisabled by default\b", "enabled by default", r)
                nr = re.sub(r"\bnot end-to-end live-verified\b",
                            "end-to-end live-verified", nr)
                if nr != r:
                    changed = True
                    reqs[i] = nr
        check(changed, "mutation setup: %s requirement disclosure not found" % label)
        mutated = _copy.deepcopy(meta)
        mutated["installation"]["requirements"] = reqs
        probs = motif_disclosure_problems(mutated, readme)
        check(any("metadata requirements" in p and label in p for p in probs),
              "mutation: removing %s requirement disclosure not caught" % label)

    pyci_marker = "- **pycisTarget (user-provided)**"
    rci_marker = "- **RcisTarget (user-provided)**"
    rci_block = _readme_bullet_block(readme, rci_marker)
    check(rci_block is not None and "**Compute**" not in rci_block
          and "Deviations from upstream" not in rci_block,
          "README RcisTarget guard block is not scoped to its bullet")
    mut_readme = _with_readme_bullet(
        readme, pyci_marker,
        lambda b: _replace_disclosure_sentence(
            " ".join(b.split()), "The pycisTarget branch is documented.") or b)
    check(mut_readme is not None and mut_readme != readme,
          "mutation setup: pycisTarget README disclosure sentence not found")
    if mut_readme is not None:
        probs = motif_disclosure_problems(meta, mut_readme)
        check(any("README pycisTarget bullet" in p for p in probs),
              "mutation: removing pycisTarget README disclosure not caught")
        check(not any("README RcisTarget bullet" in p for p in probs),
              "mutation: pycisTarget README omission falsely flags RcisTarget")
    mut_readme = _with_readme_bullet(
        readme, rci_marker,
        lambda b: _replace_disclosure_sentence(
            " ".join(b.split()), "The RcisTarget branch is documented.") or b)
    check(mut_readme is not None and mut_readme != readme,
          "mutation setup: RcisTarget README disclosure sentence not found")
    if mut_readme is not None:
        scoped = mut_readme + (
            "\n\nThe optional RcisTarget branch is disabled by default and is not "
            "covered by the default live-verified path.\n")
        probs = motif_disclosure_problems(meta, scoped)
        check(any("README RcisTarget bullet" in p for p in probs),
              "mutation: RcisTarget README disclosure outside its bullet not caught")
        check(not any("README pycisTarget bullet" in p for p in probs),
              "mutation: RcisTarget README omission falsely flags pycisTarget")
    mut_readme = _with_readme_bullet(
        readme, rci_marker,
        lambda b: _replace_disclosure_sentence(
            " ".join(b.split()),
            "The optional RcisTarget branch is enabled by default and is not covered "
            "by the default live-verified path; offline tests cover its fail-closed "
            "error handling and empty-input behavior.") or b)
    check(mut_readme is not None and mut_readme != readme,
          "mutation setup: RcisTarget README disclosure sentence not found")
    if mut_readme is not None:
        probs = motif_disclosure_problems(meta, mut_readme)
        check(any("README RcisTarget bullet" in p and "enabled by default" in p
                  for p in probs),
              "mutation: RcisTarget README 'enabled by default' false claim not caught")
    mut_readme = _with_readme_bullet(
        readme, rci_marker,
        lambda b: _replace_disclosure_sentence(
            " ".join(b.split()),
            "The optional RcisTarget branch is disabled by default and is "
            "end-to-end live-verified; offline tests cover its fail-closed error "
            "handling and empty-input behavior.") or b)
    check(mut_readme is not None and mut_readme != readme,
          "mutation setup: RcisTarget README disclosure sentence not found")
    if mut_readme is not None:
        probs = motif_disclosure_problems(meta, mut_readme)
        check(any("README RcisTarget bullet" in p and "live-verified" in p
                  for p in probs),
              "mutation: RcisTarget README live-verified false claim not caught")
    reworded = _with_readme_bullet(
        readme, rci_marker,
        lambda b: _replace_disclosure_sentence(
            " ".join(b.split()),
            "The RcisTarget branch is optional, disabled by default, and not "
            "covered by the default live-verified path.") or b)
    check(reworded is not None and reworded != readme,
          "mutation setup: RcisTarget README rewording not built")
    if reworded is not None:
        probs = motif_disclosure_problems(meta, reworded)
        check(not probs,
              "clearer RcisTarget README rewording rejected: %s" % "; ".join(probs))
    reworded = _with_readme_bullet(
        readme, pyci_marker,
        lambda b: _replace_disclosure_sentence(
            " ".join(b.split()),
            "The pycisTarget branch is optional and not end-to-end live-verified, "
            "and is disabled by default.") or b)
    check(reworded is not None and reworded != readme,
          "mutation setup: pycisTarget README rewording not built")
    if reworded is not None:
        probs = motif_disclosure_problems(meta, reworded)
        check(not probs,
              "clearer pycisTarget README rewording rejected: %s" % "; ".join(probs))

    excluded = meta.get("excluded", [])
    check(len(excluded) == 2, "metadata.json excluded list should have exactly 2 accurate items, got %d" % len(excluded))
    joined = " | ".join(excluded).lower()
    check("report rendering" in joined, "metadata excluded item 1 (report rendering) missing")
    check("annotation rows ending in .txt" in joined, "metadata excluded item 2 (.txt rows) missing")

    # Docs claim groups/databases are static blocks; verify they are really present.
    agg = text("modules/aggregate.oxoflow")
    vis = text("modules/visualize.oxoflow")
    dbs = text("modules/databases.oxoflow")
    reg = text("modules/region_enrichment.oxoflow")
    check("ATAC" in agg and "RNA" in agg, "static-block docs: aggregate groups not found")
    check("ATAC" in vis and "RNA" in vis, "static-block docs: visualize groups not found")
    check("Azimuth_2023" in dbs and "Reactome" in dbs, "static-block docs: prepare db blocks not found")
    check("LOLACore" in reg, "static-block docs: LOLA static block not found")

    # Mirror paths used in config point at shipped files.
    for rel in (
        "config/annotation.csv",
        main_cfg["db_Azimuth_2023"],
        main_cfg["db_Reactome"],
        main_cfg["lola_db_LOLACore"],
        "test/resources/enrichment_analysis/600regions_test.regions_vs_motifs.rankings.feather",
        "test/resources/enrichment_analysis/89_motifs_test.tbl",
    ):
        check((ROOT / rel).exists(), "config/docs reference missing path: %s" % rel)
    for rs in main_cfg["all_region_sets"]:
        check((ROOT / main_cfg["region_beds"] / (rs + ".bed")).is_file(),
              "missing region bed for %s" % rs)
    for gs in main_cfg["rnk_sets"]:
        check((ROOT / main_cfg["rnk_dir"] / (gs + ".csv")).is_file(),
              "missing ranked gene set for %s" % gs)
    with open(str(ROOT / "config" / "annotation.csv"), newline="") as fh:
        for row in csv.DictReader(fh):
            for col in ("features_path", "background_path"):
                p = (row.get(col) or "").strip()
                if p:
                    check((ROOT / p).is_file(), "annotation path missing: %s" % p)


def check_fixtures():
    check(not (ROOT / "test" / "fixtures").exists(),
          "duplicate test/fixtures tree still exists")
    seen = {}
    for base in ("test/data", "test/resources"):
        for p in sorted((ROOT / base).rglob("*")):
            if not p.is_file():
                continue
            # LOLA requires an identical collection.txt manifest in each
            # collection directory; those are structural, not duplicate kits.
            if p.name == "collection.txt":
                continue
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            if h in seen:
                err("duplicate fixture content: %s == %s" % (p.relative_to(ROOT), seen[h]))
            else:
                seen[h] = p.relative_to(ROOT)
    self_path = Path(__file__).resolve()
    for base in ("README.md", "metadata.json", "main.oxoflow"):
        t = (ROOT / base).read_text(encoding="utf-8", errors="ignore")
        check("test/fixtures" not in t, "stale test/fixtures reference in %s" % base)
    for sub in ("config", "modules", "scripts", "test"):
        for p in sorted((ROOT / sub).rglob("*")):
            if not p.is_file() or p.resolve() == self_path:
                continue
            if p.suffix not in (".oxoflow", ".md", ".json", ".csv", ".yaml", ".py", ".R", ".sh"):
                continue
            t = p.read_text(encoding="utf-8", errors="ignore")
            check("test/fixtures" not in t, "stale test/fixtures reference in %s" % p.relative_to(ROOT))


def check_fail_closed():
    motif = text("modules/motif_enrichment.oxoflow")
    for p in sorted((ROOT / "modules").glob("*.oxoflow")):
        code = "\n".join(line for line in p.read_text(encoding="utf-8").splitlines()
                         if not line.lstrip().startswith("#"))
        check(not re.search(r"touch\s+\{output", code),
              "masked failure pattern (touch output) in %s" % p.relative_to(ROOT))
        check(not re.search(r"\bexit\s+0\b", code),
              "masked failure pattern (exit 0) in %s" % p.relative_to(ROOT))
    check("pycistarget cistarget" in motif, "pycisTarget rule command missing")
    check("exit 1" in motif, "pycisTarget rule must fail closed with exit 1")
    check("touch {output" not in motif, "pycisTarget rule must not touch empty outputs")

    proc = text("scripts/process_results_pycisTarget.py")
    check("sys.exit(1)" in proc, "process_results_pycisTarget.py must exit nonzero on empty HDF5")
    check("quit()" not in proc, "process_results_pycisTarget.py must not silently quit() on empty HDF5")
    check("getsize" in proc, "process_results_pycisTarget.py empty-HDF5 guard missing")

    # Behavioral offline check: 0-byte HDF5 must fail and create no outputs
    # (imports after the guard keep this runnable with stdlib only).
    with tempfile.TemporaryDirectory() as td:
        empty = os.path.join(td, "empty.hdf5")
        open(empty, "wb").close()
        outs = [os.path.join(td, n) for n in ("motif.csv", "hits.csv", "cistrome.csv")]
        cmd = [sys.executable, str(ROOT / "scripts" / "process_results_pycisTarget.py"),
               empty] + outs + ["Bcell_open_regions", "Direct_annot"]
        proc_run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  universal_newlines=True)
        check(proc_run.returncode != 0,
              "process_results_pycisTarget.py returned 0 on an empty HDF5")
        check("empty" in (proc_run.stdout + proc_run.stderr).lower(),
              "process_results_pycisTarget.py empty-HDF5 failure lacks an error message")
        check(not any(os.path.exists(o) for o in outs),
              "process_results_pycisTarget.py created output files on an empty HDF5")

    rci = text("scripts/gene_enrichment_analysis_RcisTarget.R")
    idx = rci.find("error = function(e)")
    check(idx >= 0, "RcisTarget error handler missing")
    if idx >= 0:
        tail = rci[idx:]
        check("status = 1" in tail, "RcisTarget cisTarget error handler must exit nonzero")
        check("file.create(result_path)" not in tail,
              "RcisTarget cisTarget error handler must not fabricate an empty result")
        check("status = 0" not in tail,
              "RcisTarget cisTarget error handler still exits 0")
    check(rci.count("write_empty_result(result_path") == 2,
          "RcisTarget should keep exactly the two explicit empty-input early exits")
    check("file.create(result_path)" not in rci,
          "RcisTarget still creates bare zero-byte outputs without markers")


def parse_env_spec(path):
    deps = []
    in_deps = False
    dep_indent = None
    name = None
    for raw in path.read_text(encoding="utf-8").splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if not raw[0].isspace():
            key = raw.split(":", 1)[0].strip()
            if key == "name":
                name = raw.split(":", 1)[1].strip().strip("'\"")
            in_deps = key == "dependencies"
            dep_indent = None
            continue
        if not in_deps:
            continue
        clean = strip_comment(raw)
        if not clean:
            continue
        indent = len(clean) - len(clean.lstrip())
        item = clean.strip()
        if item == "pip:":
            dep_indent = None
            continue
        if not item.startswith("- "):
            continue
        if dep_indent is None:
            dep_indent = indent
        elif indent != dep_indent:
            continue
        deps.append(item[2:].strip())
    return name, deps


def check_audit_regressions(main_cfg):
    lola = text("scripts/region_enrichment_analysis_LOLA.R")
    check("runLOLA(" in lola, "LOLA script no longer calls runLOLA()")
    check("stage_lola_db" in lola and "lola-db-scratch-" in lola,
          "LOLA script must stage a per-process scratch DB (real LOLA writes sizes/cache)")
    check(re.search(r"loadRegionDB\([^\n]*useCache\s*=\s*FALSE", lola) is not None,
          "LOLA script should load from the scratch DB with useCache = FALSE")
    check(not re.search(r"res\$oddsRatio\s*<-", lola),
          "LOLA script overwrites runLOLA()'s oddsRatio column")
    check(not re.search(r"res\$b\s*/\s*res\$c", lola),
          "LOLA script still computes the non-odds-ratio b/c quantity")
    check("'oddsRatio' %in% names(res)" in lola or '"oddsRatio" %in% names(res)' in lola,
          "LOLA script should guard/preserve the supplied oddsRatio column")

    for rel in ("scripts/aggregate.py", "scripts/gene_ORA_GSEApy.py", "scripts/gene_preranked_GSEApy.py"):
        src = text(rel)
        check(re.search(r"mode\s*=\s*['\"]a['\"]", src) is None,
              "append-mode empty result output still present in %s" % rel)
        check("write_empty_output" in src, "%s should mark legitimate empty results" % rel)
        check("clear_output" in src, "%s should clear stale outputs/markers on rerun" % rel)
        check("atomic_write_csv" in src, "%s should write results atomically" % rel)
    check((ROOT / "scripts" / "result_io.py").is_file(), "scripts/result_io.py missing")
    check((ROOT / "scripts" / "empty_result.R").is_file(), "scripts/empty_result.R missing")
    for rel in ("scripts/aggregate.py", "scripts/gene_ORA_GSEApy.py",
                "scripts/enrichment_plot.R", "scripts/overview_plot.R",
                "scripts/gene_enrichment_analysis_RcisTarget.R"):
        check("legitimate" in text(rel).lower() or "empty" in text(rel).lower(),
              "%s lacks legitimate-empty marker/schema validation" % rel)

    utils = text("scripts/utils.R")
    plot = text("scripts/enrichment_plot.R")
    eval_re = re.compile(r"eval\s*\(\s*parse\s*\(\s*text")
    check(eval_re.search(utils) is None and "evaltext" not in utils,
          "scripts/utils.R still evaluates overlap strings with eval(parse())")
    check(eval_re.search(plot) is None and "evaltext" not in plot,
          "scripts/enrichment_plot.R still evaluates overlap strings with eval(parse())")
    check("parse_overlap_values" in utils and
          "prepare_enrichment_plot_data" in utils and
          "prepare_enrichment_plot_data" in plot,
          "overlap parser/plot-data helper is not wired into enrichment_plot.R")

    prep = text("scripts/prepare_databases_GSEApy.py")
    check("sys.exit(1)" in prep, "prepare_databases_GSEApy.py must exit nonzero on unsupported extension")
    check("sys.stderr" in prep, "prepare_databases_GSEApy.py should report the unsupported extension on stderr")

    export_mod = text("modules/export.oxoflow")
    exp_match = re.search(
        r'\[\[rules\]\]\s*\nname = "config_export".*?(?=\n\[\[rules\]\]|\Z)',
        export_mod, re.S)
    check(exp_match is not None, "config_export rule block not found")
    if exp_match:
        exp_block = exp_match.group(0)
        check("export_effective_config.py" in exp_block,
              "config_export must render the runtime-effective config")
        missing_refs = [k for k in main_cfg if "{config.%s}" % k not in exp_block]
        check(not missing_refs,
              "config_export shell lacks config dependency references: %s" % missing_refs)
    proc_src = text("scripts/process_results_pycisTarget.py")
    for token in ("clear_output", "write_csv_result"):
        check(token in proc_src,
              "process_results_pycisTarget.py must use %s for marker/atomic protocol" % token)
    for rel in ("scripts/region_enrichment_analysis_LOLA.R",
                "scripts/region_enrichment_analysis_GREAT.R",
                "scripts/region_gene_association_GREAT.R",
                "scripts/gene_enrichment_analysis_RcisTarget.R"):
        src = text(rel)
        check("write_empty_result" in src and "write_table_result" in src,
              "%s must use marker-aware result writers" % rel)

    annot = main_cfg.get("pycistarget_annotations_to_use")
    check(isinstance(annot, str) and bool(annot.strip()),
          "pycistarget_annotations_to_use must be a non-empty space-separated string")
    if isinstance(annot, str):
        check(not any(ch in annot for ch in "[]'\","),
              "pycistarget_annotations_to_use must not contain brackets/quotes/commas: %r" % annot)
        tokens = annot.split()
        check(len(tokens) >= 1, "pycistarget_annotations_to_use has no tokens")
        check(tokens and tokens[0] == main_cfg.get("pycistarget_term_col"),
              "pycistarget_term_col must match the first annotations_to_use entry")
    label = main_cfg.get("pycistarget_db_label")
    check(isinstance(label, str) and bool(label.strip()),
          "pycistarget_db_label must be configured")
    motif = text("modules/motif_enrichment.oxoflow")
    check("--annotations_to_use {config.pycistarget_annotations_to_use}" in motif,
          "pycisTarget rule must pass the configured annotation list")
    for rel in ("modules/motif_enrichment.oxoflow", "modules/plots.oxoflow",
                "modules/aggregate.oxoflow", "modules/visualize.oxoflow"):
        src = text(rel)
        check("{config.pycistarget_db_label}" in src,
              "pycisTarget output/label path not parameterized in %s" % rel)
        check("/pycisTarget/hg38_screen_v10clust/" not in src,
              "hardcoded pycisTarget output directory remains in %s" % rel)


def check_envs():
    envs = sorted((ROOT / "envs").glob("*.yaml"))
    check(len(envs) == 5, "expected five env specs, found %d" % len(envs))
    referenced = set()
    for p in sorted((ROOT / "modules").glob("*.oxoflow")):
        for m in re.finditer(r'conda\s*=\s*"envs/([^"]+)"', p.read_text(encoding="utf-8")):
            referenced.add(m.group(1))
            check((ROOT / "envs" / m.group(1)).is_file(),
                  "module %s references missing env spec envs/%s" % (p.name, m.group(1)))
    for p in envs:
        name, deps = parse_env_spec(p)
        check(bool(name), "env spec %s missing name:" % p.name)
        check(p.name in referenced or (name and (name + ".yaml") in referenced),
              "env spec %s is not referenced by any module" % p.name)
        check(len(deps) > 0, "env spec %s has no dependencies parsed" % p.name)
        for dep in deps:
            spec = dep.split("#", 1)[0].strip()
            ok = bool(re.match(r"^([A-Za-z0-9_.-]+::)?[A-Za-z0-9_.-]+=[^=\s]+(=[^\s]+)?$", spec))
            check(ok, "unpinned or malformed dependency in envs/%s: %r" % (p.name, spec))
        for dep in deps:
            if dep.startswith("r-r.utils"):
                check(dep == "r-r.utils=2.13.0",
                      "r-r.utils must stay pinned to the passing live host version 2.13.0")


def main():
    main_cfg = check_config_mirror()
    check_docs(main_cfg)
    check_fixtures()
    check_fail_closed()
    check_audit_regressions(main_cfg)
    check_envs()
    if ERRORS:
        print("static checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("static checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
