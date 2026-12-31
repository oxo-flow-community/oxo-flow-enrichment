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


def split_markdown_row(line):
    """Split a GFM table row on unescaped pipes (code spans do not shield pipes)."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|") and not s.endswith("\\|"):
        s = s[:-1]
    return [c.strip() for c in re.split(r"(?<!\\)\|", s)]


def _is_markdown_separator(line):
    if "|" not in line:
        return False
    cells = split_markdown_row(line)
    return bool(cells) and all(re.match(r"^:?-{3,}:?$", c) for c in cells)


def markdown_table_errors(md_text, label):
    """Return GFM pipe-table cell-count errors, ignoring fenced code blocks."""
    lines = md_text.splitlines()
    errors = []
    i = 0
    in_fence = False
    while i < len(lines):
        stripped = lines[i].lstrip()
        if stripped.startswith("```") or stripped.startswith("~~~"):
            in_fence = not in_fence
            i += 1
            continue
        if in_fence:
            i += 1
            continue
        if i + 1 < len(lines) and "|" in lines[i] and _is_markdown_separator(lines[i + 1]):
            ncols = len(split_markdown_row(lines[i]))
            sep_cells = split_markdown_row(lines[i + 1])
            if len(sep_cells) != ncols:
                errors.append("%s:%d: table separator has %d cells but header has %d"
                              % (label, i + 2, len(sep_cells), ncols))
            j = i + 2
            while j < len(lines):
                row = lines[j]
                if (not row.strip() or "|" not in row
                        or row.lstrip().startswith("```")
                        or row.lstrip().startswith("~~~")):
                    break
                cells = split_markdown_row(row)
                if len(cells) != ncols:
                    errors.append("%s:%d: table row has %d cells but header has %d"
                                  % (label, j + 1, len(cells), ncols))
                j += 1
            i = j
        else:
            i += 1
    return errors


def _markdown_section(md_text, heading):
    """Return body lines below a Markdown heading up to the next same/higher heading."""
    lines = md_text.splitlines()
    level = len(heading) - len(heading.lstrip("#"))
    start = None
    for i, line in enumerate(lines):
        if line.strip().lower() == heading.strip().lower():
            start = i + 1
            break
    if start is None:
        return ""
    end = len(lines)
    for j in range(start, len(lines)):
        m = re.match(r"^(#{1,%d})\s+" % level, lines[j])
        if m:
            end = j
            break
    return "\n".join(lines[start:end])


def _config_table_rows(md_text):
    section = _markdown_section(md_text, "### Configuration")
    rows = []
    for line in section.splitlines():
        if line.lstrip().startswith("|") and not _is_markdown_separator(line):
            cells = split_markdown_row(line)
            if len(cells) >= 2 and not cells[0].lower().startswith("key"):
                rows.append(cells)
    return rows


def _config_row(md_text, key):
    token = "`%s`" % key
    for cells in _config_table_rows(md_text):
        if token in cells[0]:
            return cells
    return None


def _inline_config_comment(config_text, key):
    patterns = (
        r"(?m)^\s*%s\s*=\s*.*?#\s*(.*)$" % re.escape(key),
        r"(?m)^%s\s*:\s*.*?#\s*(.*)$" % re.escape(key),
    )
    for pattern in patterns:
        m = re.search(pattern, config_text)
        if m:
            return m.group(1)
    return ""


def _comment_context(config_text, needle, before=14, after=2):
    lines = config_text.splitlines()
    for i, line in enumerate(lines):
        if needle in line:
            return "\n".join(lines[max(0, i - before):min(len(lines), i + after + 1)])
    return ""


def _fenced_blocks(section_text):
    return re.findall(r"```[^\n]*\n(.*?)```", section_text, re.S)


def output_tree_problems(readme):
    """Verify the README Outputs tree matches default dry-run/debug outputs."""
    problems = []
    section = _markdown_section(readme, "### Outputs")
    if not section:
        return ["README Outputs section missing"]
    fences = _fenced_blocks(section)
    if not fences:
        return ["README Outputs section has no fenced result tree"]
    tree = fences[0]
    for root in ("Bcell_open_regions", "Ery_open_regions", "Bcell_ranked",
                 "Ery_ranked", "all_regions", "ATAC", "RNA", "configs"):
        if not re.search(r"^[├└]──\s+%s(?:/|\b)" % re.escape(root), tree, re.M):
            problems.append("Outputs tree missing top-level %s/" % root)
    for sub in ("Bcell_ranked/preranked_GSEApy/", "Ery_ranked/preranked_GSEApy/"):
        if sub not in tree:
            problems.append("Outputs tree missing default preranked outputs %s" % sub)
    if "resources/" in tree:
        problems.append("Outputs tree incorrectly places cwd-relative resources/ inside result_path tree")
    if not any("resources/Corces_CellTypes/enrichment_analysis/" in f for f in fences[1:]):
        problems.append("Outputs section needs a separate working-directory resources GMT block")
    lower = section.lower()
    if "working-directory root" not in lower or "outside" not in lower:
        problems.append("Outputs section must document resources GMTs at cwd root outside result_path")
    return problems


def readme_usability_problems(readme):
    """Semantic documentation guards for config semantics, logs, thresholds, outputs."""
    problems = []

    # F2: great_map_associated_regions is top-N significant terms, not per-region mapping.
    row = _config_row(readme, "great_map_associated_regions")
    if row is None:
        problems.append("great_map_associated_regions config row missing")
    else:
        cell = " ".join(row).lower()
        if not ("0" in cell and "none" in cell):
            problems.append("great_map_associated_regions must document 0 = none")
        if not ("-1" in cell and "all" in cell and "significant" in cell):
            problems.append("great_map_associated_regions must document -1 = all significant terms")
        if not ("top" in cell and "significant" in cell):
            problems.append("great_map_associated_regions must document n = top n significant terms")
        if "each region" in cell or "maps each region" in cell:
            problems.append("great_map_associated_regions still claims each region is mapped")
        if not ("excel" in cell and ("32,767" in cell or "32767" in cell)):
            problems.append("great_map_associated_regions must warn about Excel 32,767-char cell limit")
        if not ("slow" in cell or "large" in cell):
            problems.append("great_map_associated_regions must warn about slow/large annotation output")

    # F3: cluster_summary gates columns only; rows are always clustered.
    row = _config_row(readme, "cluster_summary")
    if row is None:
        problems.append("cluster_summary config row missing")
    else:
        cell = " ".join(row).lower()
        if "rows" not in cell or "always" not in cell or "cluster" not in cell:
            problems.append("cluster_summary must document that term rows are always clustered when >1")
        if "columns" not in cell or "0" not in cell or not ("disable" in cell or "unclustered" in cell):
            problems.append("cluster_summary must document 0 disables column clustering only")
        if "rows/columns" in cell or "row/column" in cell or "0 = off" in cell:
            problems.append("cluster_summary retains the false rows/columns (0 = off) wording")

    # F4: or_cap also caps GREAT fold enrichment (log2 scale).
    row = _config_row(readme, "or_cap")
    if row is None:
        problems.append("or_cap/adjp_cap/nes_cap config row missing")
    else:
        cell = " ".join(row).lower()
        if "great" not in cell or "fold" not in cell:
            problems.append("or_cap must document that it applies to GREAT fold enrichment")
        if "log2" not in cell:
            problems.append("or_cap must document the log2 effect-size scale")
        if "odds ratio" not in cell:
            problems.append("or_cap must retain ORA/LOLA odds-ratio documentation")
        if "or tools" in cell:
            problems.append("or_cap retains the odds-ratio-only 'OR tools' wording")

    # F5: rule logs are not materialized under logs/rules on pinned v0.38.0.
    lower = readme.lower()
    for pattern in (r"rule logs are written under\s+`?logs/rules/",
                    r"rule log under\s+`?logs/rules/"):
        if re.search(pattern, lower):
            problems.append("README claims rule logs are written under logs/rules/")
    for token in (".oxo-flow/logs/oxo-flow.log", "stderr_tail", "stdout_tail",
                  "checkpoint.json", "logs/rules"):
        if token not in lower:
            problems.append("README troubleshooting must document actual log location token %r" % token)
    if "stderr/stdout are written to `.oxo-flow/logs/oxo-flow.log`" in lower:
        problems.append("README overstates what the engine run log captures")
    if "not materialized" not in lower:
        problems.append("README must say declared logs/rules files are not materialized")

    # F6: Outputs tree includes per-gene-set preranked outputs and cwd-relative resources.
    problems.extend(output_tree_problems(readme))

    # F7: adjp_th_* are summary-plot / GREAT annotation cutoffs, not CSV filters.
    for key, label, extra in (
            ("adjp_th_ORA_GSEApy", "ORA/preranked adjp_th", ()),
            ("adjp_th_GREAT", "GREAT/LOLA adjp_th", ("great", "annotation")),
            ("adjp_th_pycisTarget", "motif adjp_th", ("pycistarget_nes_threshold",
                                                       "rcistarget_nesthreshold"))):
        row = _config_row(readme, key)
        if row is None:
            problems.append("%s config row missing" % label)
            continue
        cell = " ".join(row).lower()
        if "summary-plot" not in cell:
            problems.append("%s must be labelled summary-plot only" % label)
        if not ("not filtered" in cell or "do not filter" in cell):
            problems.append("%s must state that result CSVs are not filtered" % label)
        if "stars" not in cell or "specificterms" not in cell:
            problems.append("%s must say it controls summary-plot stars/specificTerms" % label)
        for token in extra:
            if token not in cell:
                problems.append("%s must mention %r" % (label, token))
        if label == "motif adjp_th" and not ("3" in cell and "5" in cell):
            problems.append("motif adjp_th row must distinguish summary-plot 5 from tool threshold 3")
    section = _markdown_section(readme, "### Configuration").lower()
    if "threshold scope" not in section:
        problems.append("README Configuration section missing threshold-scope note")
    for token in ("pycistarget_nes_threshold", "rcistarget_nesthreshold",
                  "do not filter", "summary-plot"):
        if token not in section:
            problems.append("README threshold-scope note missing %r" % token)
    return problems


def config_comment_problems(main_text, config_text):
    """Verify the inline comments in main.oxoflow and config/config.yaml match scripts."""
    problems = []
    for label, text in (("main.oxoflow", main_text), ("config/config.yaml", config_text)):
        lower = text.lower()
        great = _inline_config_comment(text, "great_map_associated_regions").lower()
        if not ("0 = none" in great and "-1 = all significant" in great
                and "top" in great and "significant" in great):
            problems.append("%s great_map_associated_regions comment lacks 0/-1/top-n semantics" % label)
        if "excel" not in great or not ("32,767" in great or "32767" in great):
            problems.append("%s great_map_associated_regions comment lacks Excel cell-limit caveat" % label)
        if "map each region" in great:
            problems.append("%s great_map_associated_regions comment still maps each region" % label)
        cluster = _inline_config_comment(text, "cluster_summary").lower()
        if "rows are always clustered" not in cluster or "columns" not in cluster:
            problems.append("%s cluster_summary comment must say rows always clustered, columns gated" % label)
        if "rows/columns" in cluster or "0 = off" in cluster:
            problems.append("%s cluster_summary comment retains rows/columns (0 = off)" % label)
        orcap = _inline_config_comment(text, "or_cap").lower()
        if not ("great" in orcap and "fold" in orcap and "log2" in orcap and "odds ratio" in orcap):
            problems.append("%s or_cap comment must cover GREAT fold enrichment and ORA/LOLA odds ratios" % label)
        if "or tools" in orcap:
            problems.append("%s or_cap comment retains odds-ratio-only 'OR tools'" % label)
        ctx = _comment_context(text, "adjp_th_ORA_GSEApy").lower()
        if "summary-plot" not in ctx or "do not filter" not in ctx:
            problems.append("%s adjp_th comment block must say summary-plot only / does not filter CSVs" % label)
        for token in ("pycistarget_nes_threshold", "rcistarget_nesthreshold"):
            if token not in ctx:
                problems.append("%s adjp_th comment block must name tool threshold %s" % (label, token))
    return problems


def script_semantics_problems(main_cfg):
    """Tie documentation guards to the actual R/module script behavior."""
    problems = []
    overview = text("scripts/overview_plot.R")
    great = text("scripts/region_enrichment_analysis_GREAT.R")
    motif = text("modules/motif_enrichment.oxoflow")
    visualize = text("modules/visualize.oxoflow")
    ov = re.sub(r"\s+", " ", overview)
    gl = re.sub(r"\s+", " ", great)

    # F2 script behavior: 0 none, -1 all significant, n top-n significant terms.
    for token in ("map_associated_regions != 0", "map_associated_regions == -1",
                  "map_associated_regions > 0", "<= adjp_th",
                  "needs_annotation[significant] <- TRUE"):
        if token not in gl:
            problems.append("GREAT mapping semantics changed (missing %r)" % token)
    if "maps each region" in gl or "map each region" in gl:
        problems.append("GREAT script comment still claims each region mapping")

    # F3 script behavior: rows always clustered, columns gated by cluster_flag.
    if "if (nrow(effect_df)>1){ hc_rows <- hclust(dist(effect_df))" not in ov:
        problems.append("overview_plot.R no longer always clusters term rows when >1")
    if "if (ncol(effect_df)>1 & cluster_flag){ hc_cols <- hclust(dist(t(effect_df)))" not in ov:
        problems.append("overview_plot.R expected column clustering gated by cluster_flag")
    if "plot_df$terms <- factor(plot_df$terms,levels=hc_row_names)" not in ov:
        problems.append("overview_plot.R expected row factor ordering by hclust order")
    if "if (cluster_flag){ plot_df$feature_set <- factor(plot_df$feature_set, levels=hc_col_names)" not in ov:
        problems.append("overview_plot.R expected feature_set ordering gated by cluster_flag")

    # F4 script behavior: or_cap/log2 apply to GREAT fold enrichment.
    if 'if (tool!="preranked_GSEApy" & tool!="pycisTarget" & tool!="RcisTarget"){ effect_df <- log2(effect_df) }' not in ov:
        problems.append("overview_plot.R log2 effect transform condition changed")
    if ('if(tool!="pycisTarget" & tool!="RcisTarget"){' not in ov
            or "effect_df[effect_df > effect_cap] <- effect_cap" not in ov):
        problems.append("overview_plot.R effect cap condition changed")
    if 'paste0("log2(",effect_col,")")' not in overview:
        problems.append("overview_plot.R GREAT fill label no longer uses log2(effect_col)")
    if main_cfg.get("cn_GREAT_effect_size") != "fold_enrichment_hyper":
        problems.append("cn_GREAT_effect_size must stay fold_enrichment_hyper")
    great_cap_lines = [l for l in visualize.splitlines()
                       if "overview_plot.R" in l and " GREAT " in l and "{config.or_cap}" in l]
    if len(great_cap_lines) < 2:
        problems.append("visualize GREAT blocks must pass config.or_cap")

    # F5 script/module behavior: log paths are declared under logs/rules/.
    if 'log = "logs/rules/' not in text("modules/export.oxoflow"):
        problems.append("export rule log declarations changed unexpectedly")

    # F7 script behavior: adjp_th only in summary plots and GREAT annotation;
    # motif tool thresholds are separate.
    allowed_adjp = {"overview_plot.R", "region_enrichment_analysis_GREAT.R"}
    for p in sorted((ROOT / "scripts").glob("*")):
        if not p.is_file() or p.suffix not in (".R", ".py"):
            continue
        if p.name in allowed_adjp or p.name == "check_static.py":
            continue
        if "adjp_th" in p.read_text(encoding="utf-8", errors="ignore"):
            problems.append("producer script %s unexpectedly consumes adjp_th" % p.name)
    top_block = re.search(r'if \(type == "topTerms"\)\{(.*?)\} else if \(type == "specificTerms"\)',
                          overview, re.S)
    if not top_block or "adjp_th" in top_block.group(1):
        problems.append("overview_plot.R topTerms selection must not be governed by adjp_th")
    m_spec = re.search(r'else if \(type == "specificTerms"\)\{(.*?)\} else \{', overview, re.S)
    if not m_spec or "adjp_th" not in m_spec.group(1):
        problems.append("overview_plot.R specificTerms selection should use adjp_th")
    if "--nes_threshold {config.pycistarget_nes_threshold}" not in motif:
        problems.append("pycisTarget tool must use pycistarget_nes_threshold")
    if "{config.rcistarget_nesThreshold}" not in motif:
        problems.append("RcisTarget tool must use rcistarget_nesThreshold")
    for key, expected in (("pycistarget_nes_threshold", 3),
                          ("rcistarget_nesThreshold", 3),
                          ("adjp_th_pycisTarget", 5),
                          ("adjp_th_RcisTarget", 5)):
        if main_cfg.get(key) != expected:
            problems.append("threshold %s expected %r, got %r"
                            % (key, expected, main_cfg.get(key)))
    return problems


def check_markdown_tables():
    docs = sorted(ROOT.glob("*.md"))
    if (ROOT / "docs").is_dir():
        docs += sorted((ROOT / "docs").rglob("*.md"))
    check(bool(docs), "no Markdown docs found for table validation")
    for p in docs:
        for problem in markdown_table_errors(p.read_text(encoding="utf-8"), p.name):
            err(problem)
    broken = "| h1 | h2 | h3 |\n|---|---|---|\n| a | b | `|x|` |\n"
    check(bool(markdown_table_errors(broken, "mutation-broken.md")),
          "mutation: unescaped pipe inside code span not caught in Markdown table")
    escaped = "| h1 | h2 | h3 |\n|---|---|---|\n| a | b | `\\|x\\|` |\n"
    check(not markdown_table_errors(escaped, "mutation-escaped.md"),
          "valid escaped-pipe Markdown table falsely flagged")


def check_usability_docs(main_cfg):
    readme = text("README.md")
    main_text = text("main.oxoflow")
    config_text = text("config/config.yaml")
    problems = (readme_usability_problems(readme)
                + config_comment_problems(main_text, config_text)
                + script_semantics_problems(main_cfg))
    for p in problems:
        err(p)

    # Mutation self-tests: the old false claims must be rejected.
    old_rows = (
        ("great_map_associated_regions", "| `great_map_associated_regions` | `1` | `1` maps each region to associated genes. |"),
        ("cluster_summary", "| `top_terms_n`, `cluster_summary` | `5`, `1` | Top terms per feature set; `1` clusters summary-plot rows/columns (`0` = off). |"),
        ("or_cap", "| `adjp_cap`, `or_cap`, `nes_cap` | `4`, `5`, `5` | Summary-plot caps: `-log10(adjusted p)`, `|log2(odds ratio)|`, and `|NES|`. |"),
        ("adjp_th_ORA_GSEApy", "| `adjp_th_ORA_GSEApy`, `adjp_th_preranked_GSEApy` | `0.05`, `0.05` | **Adjusted p-value** cutoff; significant when `adjusted_p <= threshold`. |"),
    )
    for key, old_row in old_rows:
        mutated = None
        for i, line in enumerate(readme.splitlines()):
            if line.startswith("|") and ("`%s`" % key) in line:
                lines = readme.splitlines()
                lines[i] = old_row
                mutated = "\n".join(lines) + "\n"
                break
        check(mutated is not None, "mutation setup: %s README row not found" % key)
        if mutated is not None:
            check(bool(readme_usability_problems(mutated)),
                  "mutation: old %s semantics not caught" % key)

    old_log = readme.replace("those files are not materialized",
                             "Rule logs are written under `logs/rules/`")
    check(old_log != readme, "mutation setup: log sentence not found")
    if old_log != readme:
        check(bool(readme_usability_problems(old_log)),
              "mutation: false logs/rules claim not caught")

    no_ranked = readme.replace("├── Bcell_ranked/preranked_GSEApy/\n", "")
    check(no_ranked != readme, "mutation setup: Bcell_ranked tree line not found")
    if no_ranked != readme:
        check(bool(output_tree_problems(no_ranked)),
              "mutation: omitted per-gene-set preranked tree not caught")

    resource_in_tree = readme.replace(
        "└── configs/\n",
        "resources/Corces_CellTypes/enrichment_analysis/{Azimuth_2023,Reactome}.gmt\n└── configs/\n")
    check(resource_in_tree != readme, "mutation setup: configs tree line not found")
    if resource_in_tree != readme:
        check(bool(output_tree_problems(resource_in_tree)),
              "mutation: resources inside result tree not caught")

    bad_main = main_text.replace(
        "0 = none; -1 = all significant terms; n >= 1 = top n significant terms",
        "1 = map each region to its associated genes")
    check(bad_main != main_text, "mutation setup: main.oxoflow great mapping comment not found")
    if bad_main != main_text:
        check(bool(config_comment_problems(bad_main, config_text)),
              "mutation: old main.oxoflow great mapping comment not caught")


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


def port_engine_contract_problems(meta):
    """metadata.json engine contract (workflow-repo-spec schema table).

    A port must declare the UPSTREAM workflow engine in ``engine``
    (``snakemake`` or ``nextflow``); ``oxo-flow`` is reserved for originals.
    The oxo-flow runtime floor is a separate field and must stay declared in
    ``installation.engine``.
    """
    problems = []
    if meta.get("origin") == "port" and meta.get("engine") not in ("snakemake", "nextflow"):
        problems.append(
            "origin=port must declare the upstream workflow engine "
            "(snakemake|nextflow) in engine, got %r; the oxo-flow runtime "
            "floor belongs in installation.engine" % (meta.get("engine"),))
    if "oxo-flow" not in meta.get("installation", {}).get("engine", ""):
        problems.append("metadata installation.engine must keep declaring the oxo-flow runtime requirement")
    return problems


def check_metadata_engine_contract():
    meta = json.loads(text("metadata.json"))
    for problem in port_engine_contract_problems(meta):
        check(False, "metadata engine contract: %s" % problem)
    # Mutation self-checks: the historical wrong value (a port claiming
    # engine=oxo-flow) and a dropped oxo-flow runtime floor must both be
    # flagged by the contract helper.
    mutations = [
        (lambda m: m.__setitem__("engine", "oxo-flow"), "engine=oxo-flow"),
        (lambda m: m.pop("installation"), "missing installation"),
        (lambda m: m.__setitem__("engine", None), "engine=null"),
    ]
    for mutate, label in mutations:
        mutated = json.loads(json.dumps(meta))
        mutate(mutated)
        check(port_engine_contract_problems(mutated),
              "metadata engine contract did not catch mutation: %s" % label)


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


def check_gated_shell_hardening():
    """Every optional motif rule must use the shared fail-closed shell pattern.

    The rendered-shell test/test_gated_rendered.py executes the same guards and
    mutation self-tests; this static check fails fast when an edit drops a
    helper call from a rule template (including without an engine binary).
    """
    helper_path = ROOT / "scripts" / "result_shell.sh"
    check(helper_path.is_file(), "scripts/result_shell.sh missing")
    if helper_path.is_file():
        helper = helper_path.read_text(encoding="utf-8")
        for fn in ("stage_canonical", "remove_path_shape_safe",
                   "clear_declared_output", "guard_input_inside_output",
                   "publish_staged_file", "validate_declared_output"):
            check(re.search(r"^%s\(\)\s*\{" % re.escape(fn), helper, re.M) is not None,
                  "result_shell.sh missing function %s()" % fn)
        check("legitimate empty result" in helper,
              "result_shell.sh marker header missing")
        helper_rm = len(re.findall(r"^\s*rm\s+", helper, re.M))
        check(helper_rm == 7,
              "result_shell.sh rm calls changed unexpectedly (%d, expected 7)" % helper_rm)
        check(re.search(r"^\s*trap\s", helper, re.M) is None,
              "result_shell.sh must not install a trap itself (caller owns scratch)")
    marker_strings = set()
    for rel in ("scripts/result_io.py", "scripts/empty_result.R", "scripts/result_shell.sh"):
        m = re.search(r'EMPTY_MARKER_HEADER\s*(?:=|<-)\s*["\']([^"\']+)["\']',
                      text(rel))
        check(m is not None, "EMPTY_MARKER_HEADER missing in %s" % rel)
        if m:
            marker_strings.add(m.group(1))
    check(len(marker_strings) == 1,
          "legitimate-empty marker header drift across scripts: %r" % marker_strings)

    gated_names = {
        "region_motif_enrichment_analysis_pycisTarget": "staged",
        "process_results_pycisTarget": "direct",
        "gene_motif_enrichment_analysis_RcisTarget": "direct",
        "plot_enrichment_result_pycisTarget_hg38_screen_v10clust": "staged",
        "plot_enrichment_result_RcisTarget_hg38_500bp_up_100bp_down_v10clust": "staged",
        "aggregate_pycisTarget_hg38_screen_v10clust_ATAC": "direct",
        "aggregate_RcisTarget_hg38_500bp_up_100bp_down_v10clust_ATAC": "direct",
        "visualize_pycisTarget_hg38_screen_v10clust_ATAC": "staged",
        "visualize_RcisTarget_hg38_500bp_up_100bp_down_v10clust_ATAC": "staged",
    }
    seen = set()
    for rel in ("modules/motif_enrichment.oxoflow", "modules/plots.oxoflow",
                "modules/aggregate.oxoflow", "modules/visualize.oxoflow"):
        src = text(rel)
        for m in re.finditer(r'\[\[rules\]\]\s*\nname = "([^"]+)".*?(?=\n\[\[rules\]\]|\Z)',
                             src, re.S):
            name, block = m.group(1), m.group(0)
            if name not in gated_names:
                continue
            seen.add(name)
            pattern = gated_names[name]
            sm = re.search(r'shell = """(.*?)"""', block, re.S)
            check(sm is not None, "%s shell block not found" % name)
            if not sm:
                continue
            shell = sm.group(1)
            for needle in ("set -euo pipefail", ". scripts/result_shell.sh",
                           'mktemp -d "${TMPDIR:-/tmp}/',
                           'cleanup() { rm -rf "$tmp"; }',
                           "trap cleanup EXIT",
                           "guard_input_inside_output",
                           "clear_declared_output",
                           "validate_declared_output"):
                check(needle in shell, "%s shell missing hardening pattern %r" % (name, needle))
            check(shell.count("rm ") == 1,
                  "%s shell must only rm scratch in cleanup (found %d rm calls)" % (
                      name, shell.count("rm ")))
            check(re.search(r'\{output\[0\]\}', shell) is not None,
                  "%s shell does not bind declared output[0]" % name)
            if pattern == "staged":
                check("publish_staged_file" in shell,
                      "%s staged rule must publish via publish_staged_file" % name)
                if name.startswith("region_motif_"):
                    check('--output_folder "$tmp"' in shell,
                          "%s must direct pycisTarget into scratch" % name)
                else:
                    check('"$STAGED' in shell,
                          "%s must render into scratch staged paths" % name)
            if name.startswith("aggregate_pycisTarget"):
                for tok in (".motif_hits.csv", ".cistromes.csv",
                            'clear_declared_output "$OUT_HITS"',
                            'clear_declared_output "$OUT_CIST"',
                            'validate_declared_output "$OUT_HITS"',
                            'validate_declared_output "$OUT_CIST"'):
                    check(tok in block or tok in shell,
                          "%s declared side output/cleanup missing: %s" % (name, tok))
    check(seen == set(gated_names),
          "gated shell hardening check missed rules: %s" % sorted(set(gated_names) - seen))

    agg = text("scripts/aggregate.py")
    read_idx = agg.find("atomic_write_csv(results_all_path, result_df)")
    check(read_idx >= 0, "aggregate.py results_all write not found")
    if read_idx >= 0:
        before = agg[:read_idx]
        check("validate_result_input(hits_path" in before
              and "validate_result_input(cistrome_path" in before,
              "aggregate.py must validate pycisTarget side inputs before publishing results_all")
    check("test/test_gated_rendered.py" in text("test/run.sh"),
          "test/run.sh must execute test/test_gated_rendered.py")
    rendered = text("test/test_gated_rendered.py")
    for tok in ("guard_input_inside_output", "clear_declared_output",
                "validate_declared_output", "trap cleanup EXIT",
                "publish_staged_file", "STUB_TOOL_TOUCH_OUTPUTS"):
        check(tok in rendered,
              "test_gated_rendered.py missing mutation/failure scenario token %r" % tok)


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
    check_metadata_engine_contract()
    check_markdown_tables()
    check_usability_docs(main_cfg)
    check_fixtures()
    check_fail_closed()
    check_gated_shell_hardening()
    check_audit_regressions(main_cfg)
    check_envs()
    if ERRORS:
        print("static checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("static checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
