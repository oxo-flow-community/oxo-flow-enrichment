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

_AUX_WORDS = (
    r"(?:(?:an?|the|be|being|been|really|truly|actually|necessarily|strictly|"
    r"considered|deemed|always|currently|presently|entirely)\s+){0,3}")
_SUBJECT_GUARD = (
    r"(?:(?!(?:\bis\b|\bare\b|\bwas\b|\bwere\b|\bbeen\b|\bbeing\b|"
    r"\benabled\b|\bdisabled\b|\blive[- ]verified\b))[^.;])*")
_NEG_OPTIONAL_RE = re.compile(
    r"\bnon[-\s]?optional\b"
    r"|\b(?:not|never|cannot)(?!\s+(?:only|just|merely)\b)\s+" + _AUX_WORDS + r"optional\b"
    r"|\b\w+n't\s+" + _AUX_WORDS + r"optional\b"
    r"|\bno\s+longer\s+(?:an?\s+)?optional\b"
    r"|\bno\s+(?:an?\s+)?optional\s+(?:motif\s+)?(?:branch|branches)\b"
    r"|\b(?:neither|nor)\s+(?:an?\s+)?optional\b"
    r"|\b(?:neither|no)\b" + _SUBJECT_GUARD
    + r"\b(?:is|are|was|were)\s+(?:not\s+)?(?:an?\s+)?optional\b")
_OPTIONAL_RE = re.compile(r"\boptional\b")
_DISABLED_RE = re.compile(
    r"\b(?:disabled|off|skipped|inactive)\b[\s,:-]*by\s+default\b"
    r"|\bby\s+default\b[\s,:-]*(?:disabled|off|skipped|inactive)\b")
_ENABLED_RE = re.compile(
    r"\b(?:enabled|on|active|runs?|running)\b[\s,:-]*by\s+default\b"
    r"|\bby\s+default\b[\s,:-]*(?:enabled|on|active|runs?|running)\b")
_NEG_ENABLED_RE = re.compile(
    r"\b(?:not|never|no\s+longer|cannot)\s+(?:be\s+|been\s+|being\s+)?"
    r"(?:enabled|on|active|runs?|running)\b[\s,:-]*by\s+default\b"
    r"|\b\w+n't\s+(?:(?:be|been|being)\s+)?(?:enabled|on|active|runs?|running)\b"
    r"[\s,:-]*by\s+default\b"
    r"|\bneither\b" + _SUBJECT_GUARD
    + r"\b(?:is|are|was|were)\s+(?:enabled|on|active|runs?|running)\b"
    r"[\s,:-]*by\s+default\b"
    r"|\bnor\s+(?:(?:is|are|was|were)\s+)?(?:enabled|on|active|runs?|running)\b"
    r"[\s,:-]*by\s+default\b"
    r"|\bby\s+default\b[\s,:-]*(?:not|never)\s+(?:be\s+)?"
    r"(?:enabled|on|active|runs?|running)\b")
_NEG_DISABLED_RE = re.compile(
    r"\b(?:not|never|cannot|no\s+longer)\s+"
    r"(?:(?:be|being|an?|the|really|truly|actually|necessarily|strictly|always)\s+){0,3}"
    r"(?:disabled|off|skipped|inactive)\b[\s,:-]*by\s+default\b"
    r"|\b\w+n't\s+"
    r"(?:(?:be|been|being|really|truly|actually|necessarily|strictly)\s+){0,2}"
    r"(?:disabled|off|skipped|inactive)\b[\s,:-]*by\s+default\b"
    r"|\bneither\b" + _SUBJECT_GUARD
    + r"\b(?:is|are|was|were)\s+(?:disabled|off|skipped|inactive)\b"
    r"[\s,:-]*by\s+default\b"
    r"|\bnor\s+(?:(?:is|are|was|were)\s+)?(?:disabled|off|skipped|inactive)\b"
    r"[\s,:-]*by\s+default\b"
    r"|\bby\s+default\b[\s,:-]*(?:not|never|cannot)\s+"
    r"(?:(?:be|being)\s+)?(?:disabled|off|skipped|inactive)\b")
_LIVE_RE = re.compile(r"\blive[- ]verified\b")
_LIVE_PATH_RE = re.compile(r"\blive[- ]verified(?:\s+default)?\s+path\b")
_NEG_LIVE_RE = re.compile(
    r"\b(?:not|never|cannot|no\s+longer)\s+(?:be\s+|been\s+|being\s+)?"
    r"(?:end-to-end\s+)?live[- ]verified\b"
    r"|\b\w+n't\s+(?:(?:be|been|being)\s+)?(?:end-to-end\s+)?live[- ]verified\b"
    r"|\bneither\b" + _SUBJECT_GUARD
    + r"\b(?:is|are|was|were)\s+(?:end-to-end\s+)?live[- ]verified\b"
    r"|\bnor\s+(?:(?:is|are|was|were)\s+)?(?:end-to-end\s+)?live[- ]verified\b"
    r"|\b(?:not\s+(?:been\s+)?(?:covered\s+by|part\s+of|included\s+in|in|on|within|subject\s+to)|"
    r"outside(?:\s+of)?|excluded\s+from|left\s+out\s+of|"
    r"never\s+(?:been\s+)?(?:covered\s+by|part\s+of|in|on))\b[^.;]*"
    r"\blive[- ]verified(?:\s+default)?\s+path\b"
    r"|\b\w+n't\s+(?:been\s+)?(?:covered\s+by|part\s+of|included\s+in|in|on|within)\b"
    r"[^.;]*\blive[- ]verified(?:\s+default)?\s+path\b"
    r"|\bnot\b[^.;]*\bcovered\s+by\b[^.;]*\blive[- ]verified\b")
_POS_LIVE_PATH_RE = re.compile(
    r"\b(?:is|are|was|were|has\s+been|have\s+been|included\s+in|covered\s+by|"
    r"part\s+of|on|within)\b[^.;]*\blive[- ]verified(?:\s+default)?\s+path\b")
_CLAIM_CUE_RE = re.compile(
    r"\b(?:optional|disabled|enabled|skipped|inactive|live[- ]verified|"
    r"by\s+default|live\s+verification|unverified)\b")
_ANAPHORA_START_RE = re.compile(r"^(?:it|its|they|them|their|both|neither|either)\b")
_DEMONSTRATIVE_START_RE = re.compile(r"^(?:this|that|these|those|such)\b")
_DEMONSTRATIVE_REF_RE = re.compile(
    r"\b(?:this|that|these|those|such)\s+"
    r"(?:(?:optional|motif|motifs|two|both|the|a|an|specific|particular|"
    r"relevant|same)\s+)*"
    r"(?:branch(?:es)?|paths?|options?|modes?|motifs?|features?)\b")


def _is_demonstrative_followup(sentence):
    return bool(_DEMONSTRATIVE_START_RE.search(sentence)
                or _DEMONSTRATIVE_REF_RE.search(sentence))


def _split_sentences(text):
    norm = " ".join(text.replace("’", "'").split()).lower()
    if not norm:
        return []
    return [s.strip() for s in re.split(r"(?<=[.!?])\s+", norm) if s.strip()]


def _overlaps(span, spans):
    start, end = span
    return any(ns < end and start < ne for ns, ne in spans)


def _optional_claims(sentence):
    neg_spans = [m.span() for m in _NEG_OPTIONAL_RE.finditer(sentence)]
    has_pos = any(not _overlaps(m.span(), neg_spans)
                  for m in _OPTIONAL_RE.finditer(sentence))
    return has_pos, bool(neg_spans)


def _default_claims(sentence):
    neg_disabled = [m.span() for m in _NEG_DISABLED_RE.finditer(sentence)]
    neg_enabled = [m.span() for m in _NEG_ENABLED_RE.finditer(sentence)]
    disabled = [m.span() for m in _DISABLED_RE.finditer(sentence)]
    enabled = [m.span() for m in _ENABLED_RE.finditer(sentence)]
    off_default = (any(not _overlaps(sp, neg_disabled) for sp in disabled)
                   or bool(neg_enabled))
    on_default = any(not _overlaps(sp, neg_enabled) for sp in enabled)
    return off_default, on_default, bool(neg_disabled)


def _has_positive_live_claim(sentence):
    neg_spans = [m.span() for m in _NEG_LIVE_RE.finditer(sentence)]
    for match in _POS_LIVE_PATH_RE.finditer(sentence):
        if not _overlaps(match.span(), neg_spans):
            return True
    path_spans = [m.span() for m in _LIVE_PATH_RE.finditer(sentence)]
    for match in _LIVE_RE.finditer(sentence):
        span = match.span()
        if _overlaps(span, neg_spans):
            continue
        if any(ps <= span[0] and span[1] <= pe for ps, pe in path_spans):
            continue
        return True
    return False


def _branch_scope_sentences(scope_text, label):
    """Return (binding, followup) sentences for label in one disclosure scope."""
    active = set()
    mentioned = set()
    binding = []
    followup = []
    all_branches = {lbl for lbl, _ in MOTIF_BRANCHES}
    for sentence in _split_sentences(scope_text):
        named = {lbl for lbl, nd in MOTIF_BRANCHES if nd in sentence}
        if named:
            active = set(named)
            mentioned.update(named)
            if label in named:
                binding.append(sentence)
            continue
        if _is_demonstrative_followup(sentence):
            targets = mentioned or all_branches
            if label in targets:
                followup.append(sentence)
            continue
        if (active and label in active
                and _ANAPHORA_START_RE.search(sentence)
                and _CLAIM_CUE_RE.search(sentence)):
            binding.append(sentence)
    return binding, followup


def _sentence_evidence(sentence):
    opt_pos, opt_neg = _optional_claims(sentence)
    off_pos, on_pos, neg_dis = _default_claims(sentence)
    return (opt_pos, opt_neg, off_pos, on_pos, neg_dis,
            bool(_NEG_LIVE_RE.search(sentence)),
            _has_positive_live_claim(sentence))


def _branch_disclosure_issues(blob, label):
    """Return claim problems binding one motif branch to its disclosure."""
    binding, followup = _branch_scope_sentences(blob, label)
    if not binding and not followup:
        return ["must name %s in the disclosure" % label]
    issues = []
    if not binding:
        issues.append("must name %s in the disclosure" % label)
    bind_ev = [_sentence_evidence(s) for s in binding]
    follow_ev = [_sentence_evidence(s) for s in followup]
    all_ev = bind_ev + follow_ev
    # Demonstrative follow-ups may reinforce a branch already disclosed in a
    # binding sentence, but cannot themselves supply the branch's disclosure.
    binding_has_claim = any(ev[0] or ev[2] or ev[5] for ev in bind_ev)
    claim_ev = bind_ev + (follow_ev if binding_has_claim else [])
    has_optional = any(ev[0] for ev in claim_ev)
    off_default = any(ev[2] for ev in claim_ev)
    not_live = any(ev[5] for ev in claim_ev)
    neg_optional = any(ev[1] for ev in all_ev)
    on_default = any(ev[3] for ev in all_ev)
    neg_disabled = any(ev[4] for ev in all_ev)
    live_claim = any(ev[6] for ev in all_ev)
    if neg_optional:
        issues.append("must not say %s is not optional" % label)
    elif not has_optional:
        issues.append("must say %s is optional" % label)
    if on_default:
        issues.append("must not say %s is enabled by default" % label)
    if neg_disabled:
        issues.append("must not negate that %s is disabled by default" % label)
    if not off_default:
        issues.append("must say %s is disabled by default" % label)
    if live_claim:
        issues.append("must not say %s is live-verified" % label)
    if not not_live:
        issues.append("must say %s is not end-to-end live-verified" % label)
    return issues


def _drop_disclosure_sentences(text):
    """Drop branch-disclosure sentences from text (used to build mutations)."""
    kept = []
    removed = False
    active = set()
    for sentence in _split_sentences(text):
        named = {lbl for lbl, nd in MOTIF_BRANCHES if nd in sentence}
        relevant = False
        if named:
            active = set(named)
            relevant = True
        elif _is_demonstrative_followup(sentence):
            relevant = True
        elif (active and _ANAPHORA_START_RE.search(sentence)
              and _CLAIM_CUE_RE.search(sentence)):
            relevant = True
        if relevant and _CLAIM_CUE_RE.search(sentence):
            removed = True
            continue
        kept.append(sentence)
    return " ".join(kept), removed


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
    # Mutation and equivalence self-tests: structural/semantic, not exact phrases.
    import copy as _copy
    desc = meta["description"]
    base_desc, dropped = _drop_disclosure_sentences(desc)
    check(dropped, "mutation setup: no description disclosure sentence found")
    base_desc = base_desc.strip()

    def _desc_problems(new_desc):
        mutated = _copy.deepcopy(meta)
        mutated["description"] = new_desc.strip()
        return motif_disclosure_problems(mutated, readme)

    def _has_problem(probs, scope, label):
        return any(scope in p and label in p for p in probs)

    # Single-branch omissions with both names retained in surrounding text.
    pyci_only = (base_desc + " The optional pycisTarget branch is disabled by "
                 "default and not end-to-end live-verified.")
    probs = _desc_problems(pyci_only)
    check(_has_problem(probs, "metadata description", "RcisTarget"),
          "mutation: pycisTarget-only description not caught for RcisTarget")
    check(not _has_problem(probs, "metadata description", "pycisTarget"),
          "mutation: pycisTarget-only description falsely flags pycisTarget")
    stray = (base_desc + " The optional pycisTarget branch and its bundled sample "
             "database are disabled by default and neither is end-to-end "
             "live-verified; the live-verified default path covers LOLA, GREAT and "
             "GSEApy ORA/preranked.")
    probs = _desc_problems(stray)
    check(_has_problem(probs, "metadata description", "RcisTarget"),
          "mutation: pycisTarget-only caveat with stray 'neither' not caught for RcisTarget")
    check(not _has_problem(probs, "metadata description", "pycisTarget"),
          "mutation: stray-neither description falsely flags pycisTarget")
    rci_only = (base_desc + " The optional RcisTarget branch is disabled by default "
                "and not end-to-end live-verified.")
    probs = _desc_problems(rci_only)
    check(_has_problem(probs, "metadata description", "pycisTarget"),
          "mutation: RcisTarget-only description not caught for pycisTarget")
    check(not _has_problem(probs, "metadata description", "RcisTarget"),
          "mutation: RcisTarget-only description falsely flags RcisTarget")

    # False/negated claims appended to guard-valid description still fail.
    for label in ("pycisTarget", "RcisTarget"):
        bad_sentences = (
            "%s is enabled by default and is end-to-end live-verified." % label,
            "The optional %s branch isn't disabled by default and is not "
            "end-to-end live-verified." % label,
            "The %s branch is not an optional branch; it is disabled by default "
            "and is not covered by the default live-verified path." % label,
            "%s is on the live-verified path." % label,
        )
        for sentence in bad_sentences:
            probs = _desc_problems(desc + " " + sentence)
            check(_has_problem(probs, "metadata description", label),
                  "mutation: appended false/negated claim not caught for %s: %r"
                  % (label, sentence))
    plural_neg = (desc + " The optional motif branches — pycisTarget and RcisTarget "
                  "— aren't disabled by default and neither is live-verified.")
    probs = _desc_problems(plural_neg)
    for label in ("pycisTarget", "RcisTarget"):
        check(_has_problem(probs, "metadata description", label),
              "mutation: contracted plural disabled negation not caught for %s" % label)
    for sentence in (
        "This optional branch is enabled by default and is end-to-end live-verified.",
        "These optional branches are enabled by default and are end-to-end live-verified.",
        "That branch is on by default and is live-verified.",
        "However, this optional branch is enabled by default and is live-verified.",
    ):
        probs = _desc_problems(desc + " " + sentence)
        for label in ("pycisTarget", "RcisTarget"):
            check(_has_problem(probs, "metadata description", label),
                  "mutation: appended demonstrative false claim not caught for %s: %r"
                  % (label, sentence))

    # Guard-accepted equivalent truthful wordings must pass.
    valid_descriptions = (
        ("per-branch sentences",
         base_desc + " The pycisTarget branch is optional, disabled by default, and "
         "not end-to-end live-verified. The RcisTarget branch is optional, disabled "
         "by default, and not end-to-end live-verified."),
        ("off/skipped + outside path synonyms",
         base_desc + " The optional pycisTarget branch is off by default and outside "
         "the default live-verified path. The optional RcisTarget branch is skipped "
         "by default and outside the default live-verified path."),
        ("neither-of wording",
         base_desc + " Neither of the optional motif branches, pycisTarget and "
         "RcisTarget, is live-verified; both are disabled by default."),
        ("contracted negative caveat",
         base_desc + " The optional pycisTarget branch isn't enabled by default and "
         "isn't live-verified. The optional RcisTarget branch is not enabled by "
         "default and is not live-verified."),
        ("demonstrative negative reinforcement",
         base_desc + " The optional pycisTarget branch is disabled by default and "
         "not end-to-end live-verified. The optional RcisTarget branch is disabled "
         "by default and not end-to-end live-verified. This optional branch is not "
         "covered by the default live-verified path. These optional branches are "
         "not enabled by default."),
        ("explicit branch + demonstrative negative follow-up",
         base_desc + " The optional pycisTarget branch is disabled by default. "
         "This optional branch is not end-to-end live-verified. "
         "The optional RcisTarget branch is disabled by default. "
         "This optional branch is not end-to-end live-verified."),
    )
    for name, new_desc in valid_descriptions:
        probs = _desc_problems(new_desc)
        check(not probs, "valid description wording rejected (%s): %s"
              % (name, "; ".join(probs)))

    # Requirements: structural per-branch omission/false-claim mutations and
    # synonym acceptance, independent of the repository's requirement wording.
    reqs = meta.get("installation", {}).get("requirements", [])
    for label, prefix in (("pycisTarget", "pycisTarget cisTarget rankings"),
                          ("RcisTarget", "RcisTarget gene-motif rankings")):
        idxs = [i for i, r in enumerate(reqs) if r.startswith(prefix)]
        check(bool(idxs), "mutation setup: missing requirements entry for %s" % label)
        if not idxs:
            continue
        for replacement, kind in (
            (prefix + " database paths.", "omission"),
            (prefix + " database paths; optional, enabled by default and "
             "end-to-end live-verified.", "false claim"),
        ):
            mutated = _copy.deepcopy(meta)
            mutated_reqs = list(mutated["installation"]["requirements"])
            mutated_reqs[idxs[0]] = replacement
            mutated["installation"]["requirements"] = mutated_reqs
            probs = motif_disclosure_problems(mutated, readme)
            check(_has_problem(probs, "metadata requirements", label),
                  "mutation: %s requirement %s not caught" % (label, kind))
        mutated = _copy.deepcopy(meta)
        mutated_reqs = list(mutated["installation"]["requirements"])
        mutated_reqs[idxs[0]] = (mutated_reqs[idxs[0]] +
                                 ". This optional branch is enabled by default and "
                                 "is end-to-end live-verified.")
        mutated["installation"]["requirements"] = mutated_reqs
        probs = motif_disclosure_problems(mutated, readme)
        check(_has_problem(probs, "metadata requirements", label),
              "mutation: %s requirement demonstrative false claim not caught" % label)
    mutated = _copy.deepcopy(meta)
    mutated_reqs = []
    for r in mutated["installation"]["requirements"]:
        if r.startswith("pycisTarget cisTarget rankings"):
            mutated_reqs.append("pycisTarget cisTarget rankings (.feather), "
                                "optional; off by default and outside the default "
                                "live-verified path")
        elif r.startswith("RcisTarget gene-motif rankings"):
            mutated_reqs.append("RcisTarget gene-motif rankings (.feather), "
                                "optional; skipped by default and outside the default "
                                "live-verified path")
        else:
            mutated_reqs.append(r)
    mutated["installation"]["requirements"] = mutated_reqs
    probs = motif_disclosure_problems(mutated, readme)
    check(not probs, "valid requirement synonym rewording rejected: %s"
          % "; ".join(probs))

    # README: structural bullet omissions/scoping/false claims and synonyms.
    pyci_marker = "- **pycisTarget (user-provided)**"
    rci_marker = "- **RcisTarget (user-provided)**"
    for label, marker in (("pycisTarget", pyci_marker), ("RcisTarget", rci_marker)):
        other = "RcisTarget" if label == "pycisTarget" else "pycisTarget"
        mut_readme = _with_readme_bullet(
            readme, marker,
            lambda b, m=marker: m + " user-provided database paths.\n")
        check(mut_readme is not None and mut_readme != readme,
              "mutation setup: %s README bullet not found" % label)
        if mut_readme is not None:
            probs = motif_disclosure_problems(meta, mut_readme)
            check(_has_problem(probs, "README %s bullet" % label, label),
                  "mutation: removing %s README disclosure not caught" % label)
            check(not _has_problem(probs, "README %s bullet" % other, other),
                  "mutation: %s README omission falsely flags %s" % (label, other))
            if label == "RcisTarget":
                scoped = mut_readme + (
                    "\n\nThe optional RcisTarget branch is off by default and outside "
                    "the default live-verified path.\n")
                probs = motif_disclosure_problems(meta, scoped)
                check(_has_problem(probs, "README RcisTarget bullet", "RcisTarget"),
                      "mutation: RcisTarget README disclosure outside its bullet not caught")
        bad_blocks = (
            (marker + " The optional %s branch is enabled by default and is "
             "end-to-end live-verified.\n" % label, "enabled/live false claim"),
            (marker + " The optional %s branch isn't disabled by default and "
             "isn't live-verified.\n" % label, "contracted disabled negation"),
            (marker + " The %s branch is not an optional branch; it is disabled "
             "by default and not end-to-end live-verified.\n" % label,
             "negated optional claim"),
        )
        for new_block, kind in bad_blocks:
            mut_readme = _with_readme_bullet(
                readme, marker, lambda b, nb=new_block: nb)
            if mut_readme is None:
                check(False, "mutation setup: %s README bullet not found" % label)
                continue
            probs = motif_disclosure_problems(meta, mut_readme)
            check(_has_problem(probs, "README %s bullet" % label, label),
                  "mutation: README %s %s not caught" % (label, kind))
        mut_readme = _with_readme_bullet(
            readme, marker,
            lambda b: " ".join(b.split()) + " This optional branch is enabled by "
                      "default and is end-to-end live-verified.\n")
        if mut_readme is not None:
            probs = motif_disclosure_problems(meta, mut_readme)
            check(_has_problem(probs, "README %s bullet" % label, label),
                  "mutation: README %s demonstrative false claim not caught" % label)
            check(not _has_problem(probs, "README %s bullet" % other, other),
                  "mutation: README %s demonstrative claim falsely flags %s"
                  % (label, other))
        mut_readme = _with_readme_bullet(
            readme, marker,
            lambda b: " ".join(b.split()) + " These optional branches are enabled "
                      "by default and are end-to-end live-verified.\n")
        if mut_readme is not None:
            probs = motif_disclosure_problems(meta, mut_readme)
            check(_has_problem(probs, "README %s bullet" % label, label),
                  "mutation: README %s plural demonstrative false claim not caught" % label)
        mut_readme = _with_readme_bullet(
            readme, marker,
            lambda b: " ".join(b.split()) + " This optional branch is not covered "
                      "by the default live-verified path.\n")
        if mut_readme is not None:
            probs = motif_disclosure_problems(meta, mut_readme)
            check(not probs, "valid README demonstrative negative caveat rejected for %s: %s"
                  % (label, "; ".join(probs)))
        new_block = (marker + ": user-provided database paths. This optional branch "
                     "is disabled by default and is not covered by the default "
                     "live-verified path; offline tests cover its fail-closed error "
                     "handling and empty-input behavior.\n")
        mut_readme = _with_readme_bullet(readme, marker, lambda b, nb=new_block: nb)
        if mut_readme is not None:
            probs = motif_disclosure_problems(meta, mut_readme)
            check(_has_problem(probs, "README %s bullet" % label, label),
                  "mutation: ambiguous demonstrative-only disclosure not rejected for %s"
                  % label)
        new_block = (marker + " optional database paths. The optional %s branch is "
                     "off by default and outside the default live-verified path; "
                     "offline tests cover its fail-closed behavior.\n" % label)
        mut_readme = _with_readme_bullet(readme, marker, lambda b, nb=new_block: nb)
        if mut_readme is not None:
            probs = motif_disclosure_problems(meta, mut_readme)
            check(not probs, "valid README synonym rewording rejected for %s: %s"
                  % (label, "; ".join(probs)))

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
