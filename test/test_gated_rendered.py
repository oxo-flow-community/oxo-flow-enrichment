#!/usr/bin/env python3
"""Rendered-shell branch tests for every gated pycisTarget/RcisTarget rule.

These tests render the production rule shells from an oxo-flow dry-run plan
with both optional motif branches enabled, then execute each rendered shell
with deterministic fixtures and stubbed tools.  Every gated instance is
exercised (not only the first scatter instance) for:

  * success with exact argv/flag assertions and stale output/marker cleanup;
  * numeric/content assertions when the real Python/R script is available;
  * tool failure, missing outputs, empty outputs (each declared output),
    missing inputs, corrupted/unmarked inputs, and output validation;
  * legitimate empty-result branches (marked empty zero-byte/header-only,
    zero-row RcisTarget, single-query/no-significant overview plots);
  * stale output shapes (regular files, directories, symlinks) and marker
    cleanup;
  * input-inside-output guard before clearing outputs;
  * mutation self-tests removing guard/clear/validate/trap/publish lines.

The tools that are too heavy for CI (pycisTarget CLI, RcisTarget R package)
and machine-specific runtimes are replaced by minimal deterministic stubs.
When the real Python+R scripts are unavailable the rendered shell is still
executed end-to-end with deterministic stub tool outputs and the script-level
semantics are reported as skipped.
"""
import csv
import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
ERRORS = []
STATS = {
    "instances": 0,
    "success": 0,
    "failures": 0,
    "edges": 0,
    "stale_shapes": 0,
    "guards": 0,
    "mutations": 0,
    "mutations_detected": 0,
    "helper_probes": 0,
    "real_python": 0,
    "real_r_plot": 0,
    "real_r_rcis": 0,
    "stub_fallbacks": 0,
}

TEMPLATE_KINDS = [
    ("region_motif_enrichment_analysis_pycisTarget", "region_motif"),
    ("process_results_pycisTarget", "process_results"),
    ("gene_motif_enrichment_analysis_RcisTarget", "rcis"),
    ("plot_enrichment_result_pycisTarget", "plot_pyci"),
    ("plot_enrichment_result_RcisTarget", "plot_rcis"),
    ("aggregate_pycisTarget", "aggregate_pyci"),
    ("aggregate_RcisTarget", "aggregate_rcis"),
    ("visualize_pycisTarget", "visualize_pyci"),
    ("visualize_RcisTarget", "visualize_rcis"),
]
EXPECTED_COUNTS = {
    "region_motif": 2,
    "process_results": 2,
    "rcis": 2,
    "plot_pyci": 2,
    "plot_rcis": 2,
    "aggregate_pyci": 1,
    "aggregate_rcis": 1,
    "visualize_pyci": 1,
    "visualize_rcis": 1,
}
STAGED_KINDS = {"region_motif", "plot_pyci", "plot_rcis", "visualize_pyci", "visualize_rcis"}
PYCI_LABEL = "custom_label"
RCIS_LABEL = "hg38_500bp_up_100bp_down_v10clust"
EMPTY_HEADER = "oxo-flow-enrichment: legitimate empty result"
PNG_SIG = b"\x89PNG\r\n\x1a\n"


def err(msg):
    ERRORS.append(msg)
    print("FAIL: %s" % msg)


def check(cond, msg):
    if not cond:
        err(msg)
    return cond


def skip(msg):
    print("SKIP: %s" % msg)


def marker(path):
    return Path(str(path) + ".empty")


def write_marker(path, reason="test legitimate empty"):
    p = Path(str(path) + ".empty")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(EMPTY_HEADER + "\nreason: %s\n" % reason, encoding="utf-8")


def marker_valid(path):
    p = Path(str(path) + ".empty")
    if not p.is_file():
        return False
    with open(str(p), encoding="utf-8") as fh:
        return fh.readline().rstrip("\n") == EMPTY_HEADER


def remove_any(path):
    p = str(path)
    if os.path.islink(p) or os.path.isfile(p):
        os.unlink(p)
    elif os.path.isdir(p):
        shutil.rmtree(p)


def clear_declared(paths):
    for p in paths:
        remove_any(p)
        remove_any(str(p) + ".empty")


def resolve_input(path):
    p = Path(path)
    return p if p.is_absolute() else (ROOT / p)


def run_cmd(cmd, env=None, timeout=120):
    return subprocess.run(cmd, cwd=str(ROOT), env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, timeout=timeout)


def read_rows(path):
    with open(str(path), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def strip_lines(command, needle):
    lines = command.splitlines(keepends=True)
    kept = [line for line in lines if needle not in line]
    check(len(kept) < len(lines), "mutation did not remove any line containing %r" % needle)
    return "".join(kept)


R_STUB_DESCRIPTION = """Package: {name}
Version: 0.0.1
Title: Offline rendered-shell test stub
Description: Minimal deterministic stub package for rendered-shell tests.
License: MIT
Author: Test <test@example.com>
Maintainer: Test <test@example.com>
"""

RCISTARGET_RENDER_STUB_R = r'''
importRankings <- function(database_path, columns) {
  if (identical(Sys.getenv("STUB_RCISTARGET_IMPORT_FAIL"), "1")) {
    stop("stub importRankings failure")
  }
  mat <- matrix(0, nrow = 2, ncol = length(columns) + 1,
                dimnames = list(c("motif_a", "motif_b"), c("features", columns)))
  for (j in seq_len(ncol(mat))) {
    mat[1, j] <- j
    mat[2, j] <- ncol(mat) - j + 1
  }
  attr(mat, "columns") <- columns
  mat
}
reRank <- function(x) x
getRanking <- function(x) {
  df <- data.frame(features = rownames(x), stringsAsFactors = FALSE)
  if (ncol(x) > 1) {
    for (j in 2:ncol(x)) df[[colnames(x)[j]]] <- x[, j]
  }
  df
}
importAnnotations <- function(path, motifsInRanking) {
  if (!file.exists(path)) stop("missing motif2tf path")
  log <- Sys.getenv("STUB_RCISTARGET_ANNOT_LOG")
  if (nzchar(log)) {
    cat(paste0("motifs=", paste(motifsInRanking, collapse = ","), "\n"),
        file = log, append = TRUE)
  }
  list(path = path, motifs = motifsInRanking)
}
cisTarget <- function(geneSets, motifRankings, motifAnnot, motifAnnot_highConfCat,
                      motifAnnot_lowConfCat, highlightTFs = NULL, nesThreshold = 3,
                      aucMaxRank = 100, geneErnMethod = "aprox",
                      geneErnMaxRank = 5000, nCores = 1, verbose = TRUE) {
  log <- Sys.getenv("STUB_RCISTARGET_LOG")
  if (nzchar(log)) {
    lines <- c(
      paste0("geneSet=", names(geneSets)[1]),
      paste0("nesThreshold=", format(nesThreshold, trim = TRUE)),
      paste0("aucMaxRank=", format(aucMaxRank, trim = TRUE)),
      paste0("geneErnMethod=", geneErnMethod),
      paste0("geneErnMaxRank=", format(geneErnMaxRank, trim = TRUE)),
      paste0("nCores=", format(nCores, trim = TRUE)),
      paste0("high=", paste(motifAnnot_highConfCat, collapse = ",")),
      paste0("low=", paste(motifAnnot_lowConfCat, collapse = ",")),
      paste0("genes=", paste(geneSets[[1]], collapse = ";")),
      paste0("motifs=", paste(motifAnnot$motifs, collapse = ","))
    )
    cat(paste0(lines, collapse = "\n"), "\n", file = log, append = TRUE)
  }
  if (identical(Sys.getenv("STUB_RCISTARGET_FAIL"), "1")) {
    stop("stub cistarget failure")
  }
  if (identical(Sys.getenv("STUB_RCISTARGET_MODE"), "zero_rows")) {
    return(data.frame(
      motif = character(0), TF_highConf = character(0), AUC = numeric(0),
      NES = numeric(0), nEnrGenes = integer(0), stringsAsFactors = FALSE))
  }
  data.frame(
    motif = c("motif_a", "motif_b"),
    TF_highConf = c("TF1 (1).; TF2 (2).", "TF3 (3)."),
    AUC = c(0.123, 0.456),
    NES = c(4.5, 5.5),
    nEnrGenes = c(7L, 3L),
    stringsAsFactors = FALSE)
}
'''

DATA_TABLE_STUB_R = r'''
fwrite <- function(x, file, ...) utils::write.csv(x, file, row.names = FALSE, quote = TRUE)
fread <- function(...) stop("stub data.table does not provide fread")
'''


PYTHON_WRAPPER = r'''#!@REAL_PYTHON@
import json, os, sys
REAL_PYTHON = sys.executable
argv = sys.argv[1:]
rec = os.environ.get("STUB_TOOL_ARGV_RECORD")
if rec:
    try:
        with open(rec, "w") as fh:
            json.dump({"tool": "python", "argv": argv,
                       "tmpdir": os.environ.get("TMPDIR", ""),
                       "cwd": os.getcwd()}, fh)
    except OSError:
        pass
td = os.environ.get("TMPDIR", "")
if td and os.environ.get("STUB_TOOL_WRITE_TEMP") == "1":
    try:
        os.makedirs(td, exist_ok=True)
        with open(os.path.join(td, "stub-tool-temp"), "w") as fh:
            fh.write("temp-sentinel\n")
    except OSError:
        pass
if os.environ.get("STUB_TOOL_FAIL") == "1":
    sys.stderr.write("stub python tool forced failure\n")
    sys.exit(3)
if os.environ.get("STUB_TOOL_NOOP") == "1":
    sys.exit(0)

def write_paths(paths, content):
    for p in paths:
        parent = os.path.dirname(p)
        if parent:
            os.makedirs(parent, exist_ok=True)
        with open(p, "w") as fh:
            fh.write(content)

def derived_outputs(argv):
    if not argv:
        return []
    base = os.path.basename(argv[0])
    if base == "process_results_pycisTarget.py" and len(argv) >= 5:
        return argv[2:5]
    if base == "aggregate.py" and "--out" in argv:
        out = argv[argv.index("--out") + 1]
        if "--tool" in argv and argv[argv.index("--tool") + 1] == "pycisTarget":
            return [out, out.replace(".csv", ".motif_hits.csv"),
                    out.replace(".csv", ".cistromes.csv")]
        return [out]
    return []

def touch_mode(paths, index):
    for i, p in enumerate(paths):
        parent = os.path.dirname(p)
        if parent:
            os.makedirs(parent, exist_ok=True)
        content = "" if index == 0 or i + 1 == index else "nonempty-placeholder\n"
        with open(p, "w") as fh:
            fh.write(content)

if os.environ.get("STUB_TOOL_TOUCH_OUTPUTS") == "1":
    paths = derived_outputs(argv)
    if paths:
        touch_mode(paths, int(os.environ.get("STUB_TOOL_TOUCH_INDEX", "0")))
        sys.exit(0)

if os.environ.get("STUB_TOOL_FAKE_SUCCESS") == "1" and argv:
    base = os.path.basename(argv[0])
    if base == "process_results_pycisTarget.py":
        inp = argv[1]
        if not os.path.isfile(inp):
            sys.stderr.write("missing input %s\n" % inp)
            sys.exit(2)
        out_main, out_hits, out_cist = argv[2], argv[3], argv[4]
        region, term = argv[5], argv[6]
        write_paths([out_main],
                    "motif,%s,AUC,NES,nEnrGenes,description\n"
                    "motif_a,TF1,0.123,4.5,7,motif_a(TF1)\n"
                    "motif_b,TF2,0.456,5.5,3,motif_b(TF2)\n" % term)
        write_paths([out_hits],
                    ",database,region_set\n"
                    "motif_a,chr1:1-100;chr2:1-100,chr1:1-100\n"
                    "motif_b,chr3:1-100,chr3:1-100\n")
        write_paths([out_cist],
                    ",database,region_set\n"
                    "TF1_(2r),chr1:1-100;chr2:1-100,chr1:1-100;chr2:1-100\n"
                    "TF2_(1r),chr3:1-100,chr3:1-100\n")
        sys.exit(0)
    if base == "aggregate.py" and "--out" in argv:
        out_idx = argv.index("--out")
        inputs = argv[1:out_idx]
        for p in inputs:
            if not os.path.isfile(p):
                sys.stderr.write("missing input %s\n" % p)
                sys.exit(2)
        out = argv[out_idx + 1]
        tool = argv[argv.index("--tool") + 1] if "--tool" in argv else ""
        db = argv[argv.index("--db") + 1] if "--db" in argv else "db"
        rows = []
        side_hits = []
        side_cist = []
        for p in inputs:
            name = os.path.basename(p).replace("_%s.csv" % db, "")
            if tool == "pycisTarget":
                rows.append("motif_a,TF1,0.123,4.5,motif_a(TF1),%s\n" % name)
                side_hits.append("motif_a,chr1:1-100;chr2:1-100,chr1:1-100,%s\n" % name)
                side_cist.append("TF1_(2r),chr1:1-100;chr2:1-100,chr1:1-100;chr2:1-100,%s\n" % name)
            else:
                rows.append("motif_a,TF1,0.123,4.5,motif_a (TF1),%s\n" % name)
        if tool == "pycisTarget":
            header = "motif,Direct_annot,AUC,NES,description,name\n"
            write_paths([out], header + "".join(rows))
            write_paths([out.replace(".csv", ".motif_hits.csv")],
                        ",database,region_set,name\n" + "".join(side_hits))
            write_paths([out.replace(".csv", ".cistromes.csv")],
                        ",database,region_set,name\n" + "".join(side_cist))
        else:
            header = "motif,TF_highConf,AUC,NES,description,name\n"
            write_paths([out], header + "".join(rows))
        sys.exit(0)

os.execv(REAL_PYTHON, [REAL_PYTHON] + sys.argv[1:])
'''


R_WRAPPER = r'''#!@REAL_PYTHON@
import json, os, sys
REAL_RSCRIPT = @REAL_RSCRIPT_JSON@
argv = sys.argv[1:]
rec = os.environ.get("STUB_TOOL_ARGV_RECORD")
if rec:
    try:
        with open(rec, "w") as fh:
            json.dump({"tool": "Rscript", "argv": argv,
                       "tmpdir": os.environ.get("TMPDIR", ""),
                       "cwd": os.getcwd()}, fh)
    except OSError:
        pass
td = os.environ.get("TMPDIR", "")
if td and os.environ.get("STUB_TOOL_WRITE_TEMP") == "1":
    try:
        os.makedirs(td, exist_ok=True)
        with open(os.path.join(td, "stub-tool-temp"), "w") as fh:
            fh.write("temp-sentinel\n")
    except OSError:
        pass
if os.environ.get("STUB_TOOL_FAIL") == "1":
    sys.stderr.write("stub Rscript forced failure\n")
    sys.exit(3)
if os.environ.get("STUB_TOOL_NOOP") == "1":
    sys.exit(0)

def r_output_paths(argv):
    if not argv:
        return []
    base = os.path.basename(argv[0])
    if base == "enrichment_plot.R" and len(argv) >= 3:
        return [argv[2]]
    if base == "overview_plot.R" and len(argv) >= 4:
        return [argv[2], argv[3]]
    if base == "gene_enrichment_analysis_RcisTarget.R" and len(argv) >= 6:
        return [argv[5]]
    return []

def write_png(path):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(b"\x89PNG\r\n\x1a\n" + b"stub-png-payload-" * 12)

def touch_mode(paths, index):
    for i, p in enumerate(paths):
        parent = os.path.dirname(p)
        if parent:
            os.makedirs(parent, exist_ok=True)
        if index == 0 or i + 1 == index:
            with open(p, "wb") as fh:
                pass
        else:
            write_png(p)

if os.environ.get("STUB_TOOL_TOUCH_OUTPUTS") == "1":
    paths = r_output_paths(argv)
    if paths:
        touch_mode(paths, int(os.environ.get("STUB_TOOL_TOUCH_INDEX", "0")))
        sys.exit(0)

if os.environ.get("STUB_TOOL_FAKE_SUCCESS") == "1" and argv:
    base = os.path.basename(argv[0])
    if base in ("enrichment_plot.R", "overview_plot.R"):
        inp = argv[1]
        if not os.path.isfile(inp):
            sys.stderr.write("missing input %s\n" % inp)
            sys.exit(2)
        for p in r_output_paths(argv):
            write_png(p)
        sys.exit(0)
    if base == "gene_enrichment_analysis_RcisTarget.R":
        for p in argv[1:5]:
            if not os.path.isfile(p):
                sys.stderr.write("missing input %s\n" % p)
                sys.exit(2)
        out = argv[5]
        region = argv[6]
        parent = os.path.dirname(out)
        if parent:
            os.makedirs(parent, exist_ok=True)
        with open(out, "w") as fh:
            fh.write("motif,TF_highConf,AUC,NES,nEnrGenes,description,name\n")
            fh.write('"motif_a","TF1 (1).;TF2 (2).",0.123,4.5,7,"motif_a (TF1; TF2)","%s"\n' % region)
            fh.write('"motif_b","TF3 (3).",0.456,5.5,3,"motif_b (TF3)","%s"\n' % region)
        sys.exit(0)

if not REAL_RSCRIPT:
    sys.stderr.write("stub Rscript: no real Rscript available\n")
    sys.exit(127)
os.execv(REAL_RSCRIPT, [REAL_RSCRIPT] + sys.argv[1:])
'''


PYCISTARGET_STUB = r'''#!@REAL_PYTHON@
import argparse, json, os, sys
p = argparse.ArgumentParser()
p.add_argument("subcommand")
p.add_argument("--cistarget_db_fname", required=True)
p.add_argument("--bed_fname", required=True)
p.add_argument("--output_folder", required=True)
p.add_argument("--fr_overlap_w_ctx_db")
p.add_argument("--auc_threshold")
p.add_argument("--nes_threshold")
p.add_argument("--rank_threshold")
p.add_argument("--path_to_motif_annotations")
p.add_argument("--annotation_version")
p.add_argument("--annotations_to_use", nargs="*", action="store", type=str, default=[])
p.add_argument("--motif_similarity_fdr")
p.add_argument("--orthologous_identity_threshold")
p.add_argument("--species")
p.add_argument("--name")
p.add_argument("--output_mode")
p.add_argument("--write_html", action="store_true")
args = p.parse_args()
record = vars(args)
record["argv"] = sys.argv[1:]
record["cwd"] = os.getcwd()
record["tmpdir"] = os.environ.get("TMPDIR", "")
if os.environ.get("STUB_PYCISTARGET_RECORD"):
    with open(os.environ["STUB_PYCISTARGET_RECORD"], "w") as fh:
        json.dump(record, fh)
mode = os.environ.get("STUB_PYCISTARGET_MODE", "success")
if os.environ.get("STUB_PYCISTARGET_FAIL") == "1" or mode == "fail":
    sys.stderr.write("stub pycistarget forced failure\n")
    sys.exit(2)
if mode == "missing":
    sys.exit(0)
for key in ("bed_fname", "cistarget_db_fname", "path_to_motif_annotations"):
    value = getattr(args, key)
    if value and not os.path.exists(value):
        sys.stderr.write("stub pycistarget: missing input %s %s\n" % (key, value))
        sys.exit(2)
outdir = args.output_folder
os.makedirs(outdir, exist_ok=True)
td = os.environ.get("TMPDIR", "")
if td and os.environ.get("STUB_TOOL_WRITE_TEMP") == "1":
    with open(os.path.join(td, "stub-pycis-temp"), "w") as fh:
        fh.write("temp-sentinel\n")
name = args.name or "stub"
hdf5 = os.path.join(outdir, "motif_enrichment_cistarget_%s.hdf5" % name)
html = os.path.join(outdir, "motif_enrichment_cistarget_%s.html" % name)
hdf5_text = json.dumps({"stub": True, "region": name, "motifs": ["motif_a", "motif_b"]}) + "\n"
html_text = "<html><body>stub cistarget %s</body></html>\n" % name
if mode == "empty_hdf5":
    open(hdf5, "wb").close()
    with open(html, "w") as fh:
        fh.write(html_text)
elif mode == "empty_html":
    with open(hdf5, "w") as fh:
        fh.write(hdf5_text)
    open(html, "wb").close()
elif mode == "partial":
    with open(hdf5, "w") as fh:
        fh.write(hdf5_text)
else:
    with open(hdf5, "w") as fh:
        fh.write(hdf5_text)
    with open(html, "w") as fh:
        fh.write(html_text)
sys.exit(0)
'''


PYPKG_STUB = r'''
import json
import os
import pandas as pd


class _Group:
    pass


def read_hdf5(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    if data.get("mode") == "raise":
        raise RuntimeError("stub corrupt HDF5")
    out = {}
    for region, info in data.get("regions", {}).items():
        g = _Group()
        rows = info.get("motif_enrichment", [])
        df = pd.DataFrame(rows)
        if len(df) > 0:
            df = df.set_index("motif")
        else:
            cols = info.get("columns", ["Direct_annot", "AUC", "NES", "nEnrGenes"])
            df = pd.DataFrame({c: [] for c in cols}, index=pd.Index([], name="motif"))
        g.motif_enrichment = df
        # Mirror pycistarget v1.1 input_output.read_hdf5/_read_region_lists:
        # nested dict-of-lists keyed by database/region_set, then name -> regions.
        for attr in ("motif_hits", "cistromes"):
            value = info.get(attr, {})
            if not (isinstance(value, dict)
                    and set(value.keys()) == {"database", "region_set"}
                    and all(isinstance(v, dict) for v in value.values())):
                raise ValueError("stub HDF5 %s has non-pycistarget shape: %r" % (
                    attr, value))
            setattr(g, attr, value)
        out[region] = g
    return out
'''


class Suite:
    def __init__(self, oxo):
        self.oxo = oxo
        self.td = tempfile.TemporaryDirectory(prefix="enrich-gated-rendered-")
        self.root = Path(self.td.name)
        self.tmpbase = self.root / "tmp"
        self.bin = self.root / "bin"
        self.pystub = self.root / "pystub"
        self.rsrc = self.root / "rsrc"
        self.rlib_rcis = self.root / "rlib_rcis"
        self.rlib_plots = self.root / "rlib_plots"
        self.regions = self.root / "regions"
        self.results = self.root / "results"
        self.sentinels = self.root / "sentinels"
        self.records = self.root / "records"
        for p in (self.tmpbase, self.bin, self.pystub, self.rsrc,
                  self.rlib_rcis, self.rlib_plots, self.regions,
                  self.results, self.sentinels, self.records):
            p.mkdir(parents=True, exist_ok=True)
        self.real_python = sys.executable
        self.rscript = shutil.which("Rscript")
        self.rbin = shutil.which("R")
        self.has_pandas = self._probe_pandas()
        self.real_r_rcis = False
        self.real_r_plot = False
        self._install_wrappers()
        self._install_pystub()
        self._install_r_stubs()
        self._make_fixtures()
        self.counter = 0
        self.instances = []
        self._build_instances()

    def _probe_pandas(self):
        try:
            p = run_cmd([self.real_python, "-c", "import pandas"], timeout=30)
            return p.returncode == 0
        except Exception:
            return False

    def _write_exec(self, path, content):
        path.write_text(content, encoding="utf-8")
        path.chmod(0o755)

    def _install_wrappers(self):
        py = PYTHON_WRAPPER.replace("@REAL_PYTHON@", self.real_python)
        self._write_exec(self.bin / "python", py)
        r = (R_WRAPPER.replace("@REAL_PYTHON@", self.real_python)
             .replace("@REAL_RSCRIPT_JSON@", json.dumps(self.rscript or "")))
        self._write_exec(self.bin / "Rscript", r)
        pyci = PYCISTARGET_STUB.replace("@REAL_PYTHON@", self.real_python)
        self._write_exec(self.bin / "pycistarget", pyci)

    def _install_pystub(self):
        pkg = self.pystub / "pycistarget"
        pkg.mkdir(parents=True, exist_ok=True)
        (pkg / "__init__.py").write_text("", encoding="utf-8")
        (pkg / "input_output.py").write_text(PYPKG_STUB, encoding="utf-8")

    def _install_one_r_stub(self, lib, name, exports, code):
        src = self.rsrc / name
        (src / "R").mkdir(parents=True, exist_ok=True)
        (src / "DESCRIPTION").write_text(R_STUB_DESCRIPTION.format(name=name),
                                         encoding="utf-8")
        (src / "NAMESPACE").write_text("".join("export(%s)\n" % e for e in exports),
                                       encoding="utf-8")
        (src / "R" / "stub.R").write_text(code, encoding="utf-8")
        try:
            p = run_cmd([self.rbin, "CMD", "INSTALL", "--no-docs", "--no-help",
                         "--library=" + str(lib), str(src)], timeout=90)
        except Exception as exc:
            return False, str(exc)
        return p.returncode == 0, p.stdout + p.stderr

    def _r_env(self, lib):
        env = os.environ.copy()
        old = env.get("R_LIBS", "")
        env["R_LIBS"] = str(lib) + (os.pathsep + old if old else "")
        return env

    def _install_r_stubs(self):
        if not (self.rscript and self.rbin):
            skip("R/Rscript unavailable; real R script execution will use stub Rscript")
            return
        ok, out = self._install_one_r_stub(
            self.rlib_rcis, "RcisTarget",
            ["importRankings", "reRank", "getRanking", "importAnnotations", "cisTarget"],
            RCISTARGET_RENDER_STUB_R)
        if not ok:
            skip("could not install RcisTarget stub package: %s" % out[-300:])
        else:
            probe = run_cmd(
                [self.rscript, "-e",
                 'cat(requireNamespace("data.table", quietly=TRUE) && '
                 '"fwrite" %in% getNamespaceExports("data.table"))'],
                env=self._r_env(self.rlib_rcis), timeout=60)
            if probe.returncode != 0 or probe.stdout.strip() != "TRUE":
                ok2, out2 = self._install_one_r_stub(
                    self.rlib_rcis, "data.table", ["fwrite"], DATA_TABLE_STUB_R)
                if not ok2:
                    skip("could not install data.table stub: %s" % out2[-200:])
            probe_r = run_cmd(
                [self.rscript, "-e",
                 'library("RcisTarget"); library("data.table"); cat("OK")'],
                env=self._r_env(self.rlib_rcis), timeout=60)
            self.real_r_rcis = (probe_r.returncode == 0 and probe_r.stdout.strip() == "OK")
            if not self.real_r_rcis:
                skip("real Rscript cannot load RcisTarget/data.table stubs: %s%s" % (
                    probe_r.stdout, probe_r.stderr))
        ok_svg, out_svg = self._install_one_r_stub(
            self.rlib_plots, "svglite", [], "")
        if not ok_svg:
            skip("could not install svglite stub package: %s" % out_svg[-300:])
        probe_plot = run_cmd(
            [self.rscript, "-e",
             'cat(all(sapply(c("ggplot2","data.table","reshape2","pheatmap"), '
             'function(p) requireNamespace(p, quietly=TRUE))) && '
             '"fread" %in% getNamespaceExports("data.table"))'],
            env=self._r_env(self.rlib_plots), timeout=60)
        self.real_r_plot = (probe_plot.returncode == 0 and probe_plot.stdout.strip() == "TRUE")
        if not self.real_r_plot:
            skip("real R plotting dependencies unavailable: %s%s" % (
                probe_plot.stdout, probe_plot.stderr))

    def _make_fixtures(self):
        for name in ("Bcell_open_regions.bed", "Ery_open_regions.bed", "all_regions.bed"):
            src = ROOT / "test/data/CorcesATAC" / name
            if src.exists():
                shutil.copy2(str(src), str(self.regions / name))
        (self.root / "pyci_db.feather").write_text("stub pycis db\n", encoding="utf-8")
        (self.root / "pyci_annot.tbl").write_text("stub annot\n", encoding="utf-8")
        (self.root / "rc_db.feather").write_text("stub rcis db\n", encoding="utf-8")
        (self.root / "rc_motif.tbl").write_text("stub motif2tf\n", encoding="utf-8")
        self.pyci_db = self.root / "pyci_db.feather"
        self.pyci_annot = self.root / "pyci_annot.tbl"
        self.rc_db = self.root / "rc_db.feather"
        self.rc_motif = self.root / "rc_motif.tbl"

    def _build_instances(self):
        overrides = [
            "region_beds=" + str(self.regions),
            "result_path=" + str(self.results),
            "pycistarget_db=" + str(self.pyci_db),
            "path_to_motif_annotations=" + str(self.pyci_annot),
            "pycistarget_db_label=" + PYCI_LABEL,
            "rcistarget_db_hg38_500bp_up_100bp_down_v10clust=" + str(self.rc_db),
            "rcistarget_motif_annot=" + str(self.rc_motif),
        ]
        p = run_cmd([self.oxo, "--json", "dry-run", "main.oxoflow"] + overrides,
                    timeout=120)
        check(p.returncode == 0, "gated dry-run failed: %s%s" % (p.stdout, p.stderr))
        data = None
        try:
            data = json.loads(p.stdout)
        except Exception as exc:
            check(False, "gated dry-run did not return JSON: %s (%s)" % (exc, p.stdout[:200]))
            return
        plan = data.get("plan", [])
        by_kind = {k: [] for k in EXPECTED_COUNTS}
        for entry in plan:
            name = entry.get("name", "")
            for prefix, kind in TEMPLATE_KINDS:
                if name.startswith(prefix):
                    by_kind[kind].append(entry)
                    break
        for kind, expected in EXPECTED_COUNTS.items():
            got = by_kind.get(kind, [])
            check(len(got) == expected,
                  "gated plan expected %d %s instance(s), got %d: %r" % (
                      expected, kind, len(got), [e.get("name") for e in got]))
            for entry in got:
                name = entry.get("name", "")
                if entry.get("status") == "skip":
                    check(False, "gated rule %s was skipped in enabled dry-run: %s" % (
                        entry.get("name"), entry.get("reason")))
                command = entry.get("command", "")
                check("set -euo pipefail" in command,
                      "%s rendered shell lacks set -euo pipefail" % entry.get("name"))
                check(". scripts/result_shell.sh" in command,
                      "%s rendered shell does not source result_shell.sh" % entry.get("name"))
                region = None
                for rs in ("Bcell_open_regions", "Ery_open_regions"):
                    if rs in name:
                        region = rs
                        break
                inst = {
                    "kind": kind,
                    "name": entry.get("name"),
                    "region": region,
                    "entry": entry,
                    "command": command,
                    "inputs": [resolve_input(x) for x in entry.get("inputs_expanded", [])],
                    "outputs": [Path(x) for x in entry.get("outputs_expanded", [])],
                }
                self.instances.append(inst)
        check(len(self.instances) == 14,
              "expected 14 gated rendered instances, got %d" % len(self.instances))

    def env(self, kind, extra=None):
        env = os.environ.copy()
        env["PATH"] = str(self.bin) + os.pathsep + env.get("PATH", "")
        env["TMPDIR"] = str(self.tmpbase)
        old_pp = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = str(self.pystub) + (os.pathsep + old_pp if old_pp else "")
        if kind == "rcis":
            old = env.get("R_LIBS", "")
            env["R_LIBS"] = str(self.rlib_rcis) + (os.pathsep + old if old else "")
        elif kind in ("plot_pyci", "plot_rcis", "visualize_pyci", "visualize_rcis"):
            old = env.get("R_LIBS", "")
            env["R_LIBS"] = str(self.rlib_plots) + (os.pathsep + old if old else "")
        if extra:
            env.update(extra)
        return env

    def run_instance(self, inst, command=None, extra_env=None, timeout=120):
        self.counter += 1
        record = self.records / ("record-%04d.json" % self.counter)
        remove_any(record)
        extra = {"STUB_PYCISTARGET_RECORD": str(record),
                 "STUB_TOOL_ARGV_RECORD": str(record)}
        if extra_env:
            extra.update(extra_env)
        env = self.env(inst["kind"], extra)
        proc = run_cmd(["bash", "-c", command if command is not None else inst["command"]],
                       env=env, timeout=timeout)
        rec = None
        if record.exists():
            try:
                rec = json.loads(record.read_text(encoding="utf-8"))
            except Exception:
                rec = None
        return proc, rec

    def scratch_prefix(self, command):
        m = re.search(r'mktemp -d "\$\{TMPDIR:-/tmp\}/([^"]+)\.XXXXXX"', command)
        return m.group(1) if m else None

    def scratch_dirs(self, prefix):
        if not prefix:
            return []
        return [p for p in self.tmpbase.iterdir()
                if p.name.startswith(prefix + ".")]

    def success_env(self, inst, force_fake=False):
        kind = inst["kind"]
        env = {"STUB_TOOL_WRITE_TEMP": "1"}
        if kind == "region_motif":
            env["STUB_PYCISTARGET_MODE"] = "success"
        elif kind in ("process_results", "aggregate_pyci", "aggregate_rcis"):
            if force_fake or not self.has_pandas:
                env["STUB_TOOL_FAKE_SUCCESS"] = "1"
        elif kind in ("plot_pyci", "plot_rcis", "visualize_pyci", "visualize_rcis"):
            if force_fake or not self.real_r_plot:
                env["STUB_TOOL_FAKE_SUCCESS"] = "1"
        elif kind == "rcis":
            if force_fake or not self.real_r_rcis:
                env["STUB_TOOL_FAKE_SUCCESS"] = "1"
        return env

    def noop_env(self, inst):
        if inst["kind"] == "region_motif":
            return {"STUB_PYCISTARGET_MODE": "missing"}
        return {"STUB_TOOL_NOOP": "1"}

    def touch_env(self, inst, index=0):
        if inst["kind"] == "region_motif":
            if index in (0, 1):
                return {"STUB_PYCISTARGET_MODE": "empty_hdf5"}
            return {"STUB_PYCISTARGET_MODE": "empty_html"}
        return {"STUB_TOOL_TOUCH_OUTPUTS": "1",
                "STUB_TOOL_TOUCH_INDEX": str(index)}

    def prepare_inputs(self, inst, variant="success"):
        kind = inst["kind"]
        if kind == "region_motif":
            for p in inst["inputs"]:
                if not p.exists():
                    check(False, "region_motif fixture input missing: %s" % p)
            return
        if kind == "process_results":
            self._write_process_hdf5(inst, variant)
        elif kind == "rcis":
            self._write_rcis_inputs(inst, variant)
        elif kind in ("plot_pyci", "plot_rcis"):
            self._write_plot_input(inst, variant)
        elif kind in ("aggregate_pyci", "aggregate_rcis"):
            self._write_aggregate_inputs(inst, variant)
        elif kind in ("visualize_pyci", "visualize_rcis"):
            self._write_visualize_input(inst, variant)

    def _write_process_hdf5(self, inst, variant):
        region = inst["region"]
        path = inst["inputs"][0]
        path.parent.mkdir(parents=True, exist_ok=True)
        if variant == "zero_byte":
            path.write_bytes(b"")
            return
        if variant == "zero_rows":
            data = {"regions": {region: {
                "columns": ["Direct_annot", "AUC", "NES", "nEnrGenes"],
                "motif_enrichment": [],
                "motif_hits": {"database": {}, "region_set": {}},
                "cistromes": {"database": {}, "region_set": {}},
            }}}
        elif variant == "corrupt":
            data = {"mode": "raise"}
        else:
            data = {"regions": {region: {
                "motif_enrichment": [
                    {"motif": "motif_a", "Direct_annot": "TF1", "AUC": 0.123,
                     "NES": 4.5, "nEnrGenes": 7},
                    {"motif": "motif_b", "Direct_annot": "TF2", "AUC": 0.456,
                     "NES": 5.5, "nEnrGenes": 3},
                ],
                # Real pycistarget v1.1 shape: each analysis group is
                # {"database": {motif_or_cistrome: [regions]},
                #  "region_set": {motif_or_cistrome: [regions]}}.  Each key
                # becomes a CSV row; columns are only index + database +
                # region_set.
                "motif_hits": {
                    "database": {
                        "motif_a": ["chr1:1-100", "chr2:1-100"],
                        "motif_b": ["chr3:1-100"],
                    },
                    "region_set": {
                        "motif_a": ["chr1:1-100"],
                        "motif_b": ["chr3:1-100"],
                    },
                },
                "cistromes": {
                    "database": {
                        "TF1_(2r)": ["chr1:1-100", "chr2:1-100"],
                        "TF2_(1r)": ["chr3:1-100"],
                    },
                    "region_set": {
                        "TF1_(2r)": ["chr1:1-100", "chr2:1-100"],
                        "TF2_(1r)": ["chr3:1-100"],
                    },
                },
            }}}
        path.write_text(json.dumps(data), encoding="utf-8")

    def _write_rcis_inputs(self, inst, variant):
        genes, bg = inst["inputs"][0], inst["inputs"][1]
        genes.parent.mkdir(parents=True, exist_ok=True)
        bg.parent.mkdir(parents=True, exist_ok=True)
        # clear input markers from previous variants
        for p in (genes, bg):
            remove_any(str(p) + ".empty")
        if variant == "zero_rows":
            genes.write_text("GENE1\nGENE2\n", encoding="utf-8")
            bg.write_text("GENE1\nGENE2\nGENE3\n", encoding="utf-8")
        elif variant == "empty_genes_marked":
            genes.write_bytes(b"")
            write_marker(genes, "test marked empty GREAT genes")
            bg.write_text("GENE1\nGENE2\nGENE3\n", encoding="utf-8")
        elif variant == "empty_background_marked":
            genes.write_text("GENE1\nGENE2\n", encoding="utf-8")
            bg.write_bytes(b"")
            write_marker(bg, "test marked empty background genes")
        elif variant == "bare_genes":
            genes.write_bytes(b"")
            bg.write_text("GENE1\nGENE2\nGENE3\n", encoding="utf-8")
        elif variant == "no_overlap":
            genes.write_text("GENE_NOT_IN_DB\n", encoding="utf-8")
            bg.write_text("GENE1\nGENE2\nGENE3\n", encoding="utf-8")
        else:
            genes.write_text("GENE1\nGENE2\n", encoding="utf-8")
            bg.write_text("GENE1\nGENE2\nGENE3\n", encoding="utf-8")
        for p in inst["inputs"][2:]:
            if not p.exists():
                p.write_text("stub ref fixture\n", encoding="utf-8")

    def _write_plot_input(self, inst, variant):
        path = inst["inputs"][0]
        path.parent.mkdir(parents=True, exist_ok=True)
        remove_any(str(path) + ".empty")
        if variant == "marked_empty":
            path.write_bytes(b"")
            write_marker(path, "test marked empty plot input")
            return
        if variant == "bare_zero":
            path.write_bytes(b"")
            return
        if variant == "malformed":
            path.write_text("description,Motif_hits\nmotif_a,5\n", encoding="utf-8")
            return
        region = inst["region"]
        if inst["kind"] == "plot_pyci":
            path.write_text(
                "description,Motif_hits,AUC,NES,name\n"
                "motif_a (TF1),5,0.123,4.5,%s\n"
                "motif_b (TF2),2,0.456,5.5,%s\n" % (region, region),
                encoding="utf-8")
        else:
            path.write_text(
                "motif,TF_highConf,AUC,NES,nEnrGenes,description,name\n"
                "motif_a,\"TF1 (1).;TF2 (2).\",0.123,4.5,7,\"motif_a (TF1; TF2)\",%s\n"
                "motif_b,TF3 (3).,0.456,5.5,3,motif_b (TF3),%s\n" % (region, region),
                encoding="utf-8")

    def _aggregate_side_paths(self, main_path):
        return [Path(str(main_path).replace(".csv", ".motif_hits.csv")),
                Path(str(main_path).replace(".csv", ".cistromes.csv"))]

    def _write_aggregate_inputs(self, inst, variant):
        inputs = inst["inputs"]
        for idx, path in enumerate(inputs):
            path.parent.mkdir(parents=True, exist_ok=True)
            remove_any(str(path) + ".empty")
            side = self._aggregate_side_paths(path)
            for sp in side:
                remove_any(sp)
                remove_any(str(sp) + ".empty")
            name = path.name.replace("_" + PYCI_LABEL + ".csv", "")
            name = name.replace("_" + RCIS_LABEL + ".csv", "")
            if variant == "all_marked_empty":
                path.write_bytes(b"")
                write_marker(path, "test marked empty aggregate input")
                for sp in side:
                    sp.write_bytes(b"")
                    write_marker(sp, "test marked empty aggregate side input")
                continue
            if variant == "unmarked_zero":
                path.write_bytes(b"")
                continue
            if variant == "header_only":
                path.write_text("motif,Direct_annot,AUC,NES,description\n", encoding="utf-8")
                continue
            if variant == "missing_side":
                path.write_text(
                    "motif,Direct_annot,AUC,NES,nEnrGenes,description\n"
                    "motif_a,TF1,0.123,%s,7,motif_a(TF1)\n"
                    "motif_b,TF2,0.456,%s,3,motif_b(TF2)\n" % (
                        "4.5" if idx == 0 else "5.5",
                        "5.5" if idx == 0 else "4.5"),
                    encoding="utf-8")
            elif inst["kind"] == "aggregate_pyci":
                path.write_text(
                    "motif,Direct_annot,AUC,NES,nEnrGenes,description\n"
                    "motif_a,TF1,0.123,%s,7,motif_a(TF1)\n"
                    "motif_b,TF2,0.456,%s,3,motif_b(TF2)\n" % (
                        "4.5" if idx == 0 else "5.5",
                        "5.5" if idx == 0 else "4.5"),
                    encoding="utf-8")
            else:
                path.write_text(
                    "motif,TF_highConf,AUC,NES,nEnrGenes,description\n"
                    "motif_a,\"TF1 (1).;TF2 (2).\",0.123,%s,7,motif_a (TF1; TF2)\n"
                    "motif_b,TF3 (3).,0.456,%s,3,motif_b (TF3)\n" % (
                        "4.5" if idx == 0 else "5.5",
                        "5.5" if idx == 0 else "4.5"),
                    encoding="utf-8")
            if inst["kind"] == "aggregate_pyci" and variant != "missing_side":
                side[0].write_text(
                    ",database,region_set\n"
                    "motif_a,db1;db2,chr1:1-100\n", encoding="utf-8")
                side[1].write_text(
                    ",database,region_set\n"
                    "TF1_(2r),db1,chr1:1-100\n", encoding="utf-8")
            elif inst["kind"] == "aggregate_pyci" and variant == "missing_side":
                for sp in side:
                    remove_any(sp)
            if inst["kind"] == "aggregate_pyci" and variant == "side_bare_zero":
                side[0].write_bytes(b"")
            elif inst["kind"] == "aggregate_pyci" and variant == "side_header_only":
                side[0].write_text("database,region_set\n", encoding="utf-8")

    def _write_visualize_input(self, inst, variant):
        path = inst["inputs"][0]
        path.parent.mkdir(parents=True, exist_ok=True)
        remove_any(str(path) + ".empty")
        if variant == "marked_empty":
            path.write_bytes(b"")
            write_marker(path, "test marked empty aggregate")
            return
        if variant == "bare_zero":
            path.write_bytes(b"")
            return
        if variant == "header_only":
            path.write_text("name,motif,description,AUC,NES\n", encoding="utf-8")
            return
        if variant == "malformed":
            path.write_text("name,description\nBcell_open_regions,motif_a\n",
                            encoding="utf-8")
            return
        if variant == "single_query":
            path.write_text(
                "name,description,AUC,NES\n"
                "Bcell_open_regions,motif_a(TF1),0.123,6.5\n"
                "Bcell_open_regions,motif_b(TF2),0.456,4.5\n",
                encoding="utf-8")
            return
        if variant == "no_sig":
            path.write_text(
                "name,description,AUC,NES\n"
                "Bcell_open_regions,motif_a(TF1),0.123,1.5\n"
                "Ery_open_regions,motif_b(TF2),0.456,2.5\n",
                encoding="utf-8")
            return
        path.write_text(
            "name,motif,description,AUC,NES,Motif_hits\n"
            "Bcell_open_regions,motif_a,motif_a(TF1),0.123,6.5,7\n"
            "Bcell_open_regions,motif_b,motif_b(TF2),0.456,4.5,3\n"
            "Ery_open_regions,motif_a,motif_a(TF1),0.123,5.5,5\n"
            "Ery_open_regions,motif_c,motif_c(TF3),0.789,3.5,2\n",
            encoding="utf-8")


def check_png(path, label, real_required=False, suite=None, kind=None):
    if not check(path.is_file(), "%s missing: %s" % (label, path)):
        return False
    data = path.read_bytes()
    ok = len(data) > 0 and data.startswith(PNG_SIG)
    check(ok, "%s is not a nonempty PNG: %s (%d bytes)" % (label, path, len(data)))
    return ok


def assert_no_markers(paths, label):
    for p in paths:
        check(not marker(p).exists() and not os.path.lexists(str(marker(p))),
              "%s left stale marker for %s" % (label, p))


def assert_outputs_absent(paths, label):
    for p in paths:
        check(not os.path.lexists(str(p)) and not os.path.lexists(str(marker(p))),
              "%s left output or marker at %s" % (label, p))


def expected_wrapper_argv(suite, inst, staged=None):
    kind = inst["kind"]
    ins = [str(x) for x in inst["inputs"]]
    outs = [str(x) for x in inst["outputs"]]
    if kind == "process_results":
        return ["scripts/process_results_pycisTarget.py", ins[0],
                outs[0], outs[1], outs[2], inst["region"], "Direct_annot"]
    if kind == "rcis":
        return ["scripts/gene_enrichment_analysis_RcisTarget.R",
                ins[0], ins[1], ins[2], ins[3], outs[0], inst["region"],
                "directAnnotation,inferredBy_Orthology",
                "inferredBy_MotifSimilarity,inferredBy_MotifSimilarity_n_Orthology",
                "3", "0.05", "aprox", "5000", "1"]
    if kind in ("plot_pyci", "plot_rcis"):
        tool = "pycisTarget" if kind == "plot_pyci" else "RcisTarget"
        db = PYCI_LABEL if kind == "plot_pyci" else RCIS_LABEL
        overlap = "Motif_hits" if kind == "plot_pyci" else "nEnrGenes"
        return ["scripts/enrichment_plot.R", ins[0], staged, tool, db,
                inst["region"], "scripts/utils.R", "25", "AUC", "NES", "NES",
                overlap, "description"]
    if kind in ("aggregate_pyci", "aggregate_rcis"):
        tool = "pycisTarget" if kind == "aggregate_pyci" else "RcisTarget"
        db = PYCI_LABEL if kind == "aggregate_pyci" else RCIS_LABEL
        return ["scripts/aggregate.py"] + ins + ["--out", outs[0],
                                                 "--group", "ATAC", "--tool", tool,
                                                 "--db", db]
    if kind in ("visualize_pyci", "visualize_rcis"):
        tool = "pycisTarget" if kind == "visualize_pyci" else "RcisTarget"
        db = PYCI_LABEL if kind == "visualize_pyci" else RCIS_LABEL
        return ["scripts/overview_plot.R", ins[0], staged[0], staged[1],
                tool, db, "ATAC", "scripts/utils.R", "description", "NES", "NES",
                "5", "4", "5", "5", "1"]
    return None


def check_success_argv(suite, inst, rec, proc):
    kind = inst["kind"]
    if kind == "region_motif":
        if not check(rec is not None, "%s stub pycistarget was not invoked" % inst["name"]):
            return
        expected = [
            "cistarget",
            "--cistarget_db_fname", str(inst["inputs"][1]),
            "--bed_fname", str(inst["inputs"][0]),
            "--output_folder", rec.get("output_folder"),
            "--fr_overlap_w_ctx_db", "0.4",
            "--auc_threshold", "0.005",
            "--nes_threshold", "3",
            "--rank_threshold", "0.05",
            "--path_to_motif_annotations", str(inst["inputs"][2]),
            "--annotation_version", "v10nr_clust",
            "--annotations_to_use", "Direct_annot", "Motif_similarity_annot",
            "Orthology_annot", "Motif_similarity_and_Orthology_annot",
            "--motif_similarity_fdr", "0.001",
            "--orthologous_identity_threshold", "0",
            "--species", "homo_sapiens",
            "--name", inst["region"],
            "--output_mode", "hdf5",
            "--write_html",
        ]
        check(rec.get("argv") == expected,
              "%s pycisTarget argv mismatch:\n got %r\n exp %r" % (
                  inst["name"], rec.get("argv"), expected))
        td = rec.get("tmpdir", "")
        check(td.startswith(str(suite.tmpbase) + os.sep),
              "%s pycisTarget TMPDIR not under suite tmpbase: %r" % (inst["name"], td))
        check(rec.get("output_folder") == td,
              "%s pycisTarget --output_folder %r is not scratch TMPDIR %r" % (
                  inst["name"], rec.get("output_folder"), td))
        return
    check(rec is not None, "%s tool wrapper did not record argv" % inst["name"])
    if not rec:
        return
    argv = rec.get("argv", [])
    if kind in ("plot_pyci", "plot_rcis") or kind in ("visualize_pyci", "visualize_rcis"):
        out_index = 2 if kind.startswith("plot_") else (2, 3)
        staged = []
        if kind.startswith("plot_"):
            staged = [argv[2] if len(argv) > 2 else ""]
        else:
            staged = [argv[2] if len(argv) > 2 else "", argv[3] if len(argv) > 3 else ""]
        dirs = [Path(x).parent for x in staged if x]
        check(all(str(d).startswith(str(suite.tmpbase) + os.sep) for d in dirs)
              and all(not d.exists() for d in dirs),
              "%s staged output path not in cleaned scratch dir: %r" % (inst["name"], staged))
        expected = expected_wrapper_argv(suite, inst, staged=staged[0] if len(staged) == 1 else staged)
        check(argv == expected,
              "%s argv mismatch:\n got %r\n exp %r" % (inst["name"], argv, expected))
    else:
        expected = expected_wrapper_argv(suite, inst)
        check(argv == expected,
              "%s argv mismatch:\n got %r\n exp %r" % (inst["name"], argv, expected))
    td = rec.get("tmpdir", "")
    check(td.startswith(str(suite.tmpbase) + os.sep),
          "%s tool TMPDIR not under suite tmpbase: %r" % (inst["name"], td))
    check(not Path(td).exists(), "%s scratch TMPDIR still exists after success: %s" % (
        inst["name"], td))


def assert_region_success_content(inst):
    hdf5, html = inst["outputs"]
    check(hdf5.is_file() and hdf5.stat().st_size > 0,
          "%s hdf5 output missing/empty" % inst["name"])
    check(html.is_file() and html.stat().st_size > 0,
          "%s html output missing/empty" % inst["name"])
    if hdf5.is_file() and hdf5.stat().st_size > 0:
        try:
            data = hdf5.read_text(encoding="utf-8")
            check(inst["region"] in data, "%s hdf5 content lacks region name" % inst["name"])
        except Exception as exc:
            check(False, "%s hdf5 content unreadable: %s" % (inst["name"], exc))
    if html.is_file() and html.stat().st_size > 0:
        check("stub cistarget" in html.read_text(encoding="utf-8"),
              "%s html content lacks deterministic stub marker" % inst["name"])


def assert_process_content(inst):
    main, hits, cist = inst["outputs"]
    rows = read_rows(main)
    check(len(rows) == 2, "%s expected 2 motif rows, got %d" % (inst["name"], len(rows)))
    if rows:
        check(rows[0].get("motif") == "motif_a",
              "%s motif row order/name wrong: %r" % (inst["name"], rows[0]))
        check(rows[0].get("description") == "motif_a(TF1)",
              "%s description formatting wrong: %r" % (inst["name"], rows[0].get("description")))
        check(abs(float(rows[0].get("AUC", "nan")) - 0.123) < 1e-9
              and abs(float(rows[0].get("NES", "nan")) - 4.5) < 1e-9,
              "%s numeric fields not preserved: %r" % (inst["name"], rows[0]))
        check(abs(float(rows[1].get("NES", "nan")) - 5.5) < 1e-9,
              "%s second row NES wrong: %r" % (inst["name"], rows[1]))
    hrows = read_rows(hits)
    check(len(hrows) == 2, "%s expected 2 motif-hit rows, got %d: %r" % (
        inst["name"], len(hrows), hrows))
    if hrows:
        check(set(hrows[0].keys()) == {"", "database", "region_set"},
              "%s motif hits CSV columns do not mirror pycistarget output: %r" % (
                  inst["name"], sorted(hrows[0].keys())))
        hmap = {r.get("", ""): r for r in hrows}
        check(hmap.get("motif_a", {}).get("database") == "chr1:1-100;chr2:1-100"
              and hmap.get("motif_a", {}).get("region_set") == "chr1:1-100"
              and hmap.get("motif_b", {}).get("database") == "chr3:1-100"
              and hmap.get("motif_b", {}).get("region_set") == "chr3:1-100",
              "%s motif hits content wrong: %r" % (inst["name"], hrows))
    crows = read_rows(cist)
    check(len(crows) == 2, "%s expected 2 cistrome rows, got %d: %r" % (
        inst["name"], len(crows), crows))
    if crows:
        check(set(crows[0].keys()) == {"", "database", "region_set"},
              "%s cistromes CSV columns do not mirror pycistarget output: %r" % (
                  inst["name"], sorted(crows[0].keys())))
        cmap = {r.get("", ""): r for r in crows}
        check(cmap.get("TF1_(2r)", {}).get("database") == "chr1:1-100;chr2:1-100"
              and cmap.get("TF1_(2r)", {}).get("region_set")
              == "chr1:1-100;chr2:1-100"
              and cmap.get("TF2_(1r)", {}).get("database") == "chr3:1-100"
              and cmap.get("TF2_(1r)", {}).get("region_set") == "chr3:1-100",
              "%s cistromes content wrong: %r" % (inst["name"], crows))


def assert_rcis_content(inst, suite, log_path):
    rows = read_rows(inst["outputs"][0])
    check(len(rows) == 2, "%s RcisTarget expected 2 rows, got %d" % (
        inst["name"], len(rows)))
    if rows:
        check(rows[0].get("description") == "motif_a (TF1; TF2)",
              "%s RcisTarget description wrong: %r" % (inst["name"], rows[0]))
        check(abs(float(rows[0].get("AUC", "nan")) - 0.123) < 1e-9
              and abs(float(rows[0].get("NES", "nan")) - 4.5) < 1e-9
              and int(rows[0].get("nEnrGenes", "-1")) == 7,
              "%s RcisTarget numeric fields wrong: %r" % (inst["name"], rows[0]))
        check(rows[0].get("name") == inst["region"],
              "%s RcisTarget name field wrong: %r" % (inst["name"], rows[0].get("name")))
        check(rows[1].get("description") == "motif_b (TF3)",
              "%s RcisTarget second description wrong: %r" % (inst["name"], rows[1]))
    check(log_path.exists(), "%s RcisTarget stub did not write parameter log" % inst["name"])
    if log_path.exists():
        text = log_path.read_text(encoding="utf-8").strip()
        fields = dict(line.split("=", 1) for line in text.splitlines() if "=" in line)
        expected = {
            "geneSet": inst["region"],
            "nesThreshold": "3",
            "aucMaxRank": "0.2",
            "geneErnMethod": "aprox",
            "geneErnMaxRank": "5000",
            "nCores": "1",
            "high": "directAnnotation,inferredBy_Orthology",
            "low": "inferredBy_MotifSimilarity,inferredBy_MotifSimilarity_n_Orthology",
            "genes": "GENE1;GENE2",
            "motifs": "motif_a,motif_b",
        }
        for key, value in expected.items():
            check(fields.get(key) == value,
                  "%s RcisTarget param %s=%r expected %r (log=%r)" % (
                      inst["name"], key, fields.get(key), value, text))


def assert_aggregate_content(inst):
    outs = inst["outputs"]
    rows = read_rows(outs[0])
    check(len(rows) == 4, "%s expected 4 aggregated rows, got %d" % (
        inst["name"], len(rows)))
    names = sorted(r.get("name", "") for r in rows)
    check(names == ["Bcell_open_regions", "Bcell_open_regions",
                    "Ery_open_regions", "Ery_open_regions"],
          "%s aggregated names wrong: %r" % (inst["name"], names))
    by_key = {(r.get("name"), r.get("motif")): r for r in rows}
    expected_nes = {
        ("Bcell_open_regions", "motif_a"): 4.5,
        ("Bcell_open_regions", "motif_b"): 5.5,
        ("Ery_open_regions", "motif_a"): 5.5,
        ("Ery_open_regions", "motif_b"): 4.5,
    }
    for key, expected in expected_nes.items():
        row = by_key.get(key, {})
        check(abs(float(row.get("NES", "nan")) - expected) < 1e-9,
              "%s aggregated NES for %r wrong: %r" % (inst["name"], key, row))
    if inst["kind"] == "aggregate_pyci":
        hrows = read_rows(outs[1])
        crows = read_rows(outs[2])
        check(len(hrows) == 2 and sorted(r.get("name", "") for r in hrows)
              == ["Bcell_open_regions", "Ery_open_regions"],
              "%s aggregate motif-hits side output wrong: %r" % (inst["name"], hrows))
        check(all(r.get("database") == "db1;db2"
                  and r.get("region_set") == "chr1:1-100" for r in hrows),
              "%s aggregate motif-hits columns/content wrong: %r" % (inst["name"], hrows))
        check(len(crows) == 2 and all(r.get("database") == "db1"
                                      and r.get("region_set") == "chr1:1-100"
                                      for r in crows),
              "%s aggregate cistromes side output wrong: %r" % (inst["name"], crows))


def test_result_shell_helpers(suite):
    """Probe defensive helper branches not reached by ordinary rule runs."""
    helper = shlex.quote(str(SCRIPTS / "result_shell.sh"))
    root = suite.root / "helper-probes"
    root.mkdir(parents=True, exist_ok=True)

    def q(path):
        return shlex.quote(str(path))

    def bash(body, env=None):
        script = "set -euo pipefail\n. %s\n%s" % (helper, body)
        return run_cmd(["bash", "-c", script], env=env, timeout=60)

    def probe(cond, msg):
        STATS["helper_probes"] += 1
        check(cond, "result_shell helper probe: " + msg)

    # validate_declared_output: nonempty, missing, unmarked zero, invalid
    # marker header, valid marker, require_nonempty.
    p_ok = root / "validate-ok.csv"
    p_ok.write_text("data\n", encoding="utf-8")
    pr = bash("validate_declared_output %s" % q(p_ok))
    probe(pr.returncode == 0, "nonempty output was rejected: %s%s" % (
        pr.stdout, pr.stderr))
    pr = bash("validate_declared_output %s" % q(root / "validate-missing.csv"))
    probe(pr.returncode != 0, "missing output was accepted")
    p_zero = root / "validate-zero.csv"
    p_zero.write_bytes(b"")
    pr = bash("validate_declared_output %s" % q(p_zero))
    probe(pr.returncode != 0 and "without a legitimate-empty marker" in pr.stderr,
          "unmarked zero-byte output was accepted: %s%s" % (pr.stdout, pr.stderr))
    mk = marker(p_zero)
    mk.write_text("wrong-header\n", encoding="utf-8")
    pr = bash("validate_declared_output %s" % q(p_zero))
    probe(pr.returncode != 0 and "invalid header" in pr.stderr,
          "invalid marker header was accepted: %s%s" % (pr.stdout, pr.stderr))
    write_marker(p_zero, "helper probe")
    pr = bash("validate_declared_output %s" % q(p_zero))
    probe(pr.returncode == 0, "valid marked-empty output was rejected: %s%s" % (
        pr.stdout, pr.stderr))
    pr = bash("validate_declared_output %s 1" % q(p_zero))
    probe(pr.returncode != 0 and "non-empty output required" in pr.stderr,
          "require_nonempty accepted marked-empty output: %s%s" % (
              pr.stdout, pr.stderr))

    # guard_input_inside_output: strict input-inside-output, output-inside-
    # input-directory, and normal distinct paths.
    gout = root / "guard-out-dir"
    gout.mkdir(parents=True, exist_ok=True)
    gin = gout / "input.bed"
    gin.write_text("chr1\n", encoding="utf-8")
    pr = bash("guard_input_inside_output %s %s" % (q(gin), q(gout)))
    probe(pr.returncode != 0 and "lies inside declared output path" in pr.stderr,
          "input inside output directory was accepted: %s%s" % (pr.stdout, pr.stderr))
    gindir = root / "guard-input-dir"
    gindir.mkdir(parents=True, exist_ok=True)
    gout_inside = gindir / "out.csv"
    pr = bash("guard_input_inside_output %s %s" % (q(gindir), q(gout_inside)))
    probe(pr.returncode != 0 and "lies inside input directory" in pr.stderr,
          "output inside input directory was accepted: %s%s" % (pr.stdout, pr.stderr))
    gother = root / "guard-other"
    gother.mkdir(parents=True, exist_ok=True)
    pr = bash("guard_input_inside_output %s %s" % (
        q(gin), q(gother / "out.csv")))
    probe(pr.returncode == 0, "distinct input/output paths were rejected: %s%s" % (
        pr.stdout, pr.stderr))

    # stage_canonical must fail closed on a symlink loop rather than returning
    # an unresolved path after the hop bound.
    loopdir = root / "loop"
    loopdir.mkdir(parents=True, exist_ok=True)
    a, b = loopdir / "a", loopdir / "b"
    os.symlink("b", str(a))
    os.symlink("a", str(b))
    pr = bash("stage_canonical %s" % q(a))
    probe(pr.returncode != 0 and "cannot resolve path" in pr.stderr,
          "symlink loop was not rejected: %s%s" % (pr.stdout, pr.stderr))
    pr = bash("guard_input_inside_output %s %s" % (q(a), q(gother / "out.csv")))
    probe(pr.returncode != 0 and "cannot resolve input path" in pr.stderr,
          "guard accepted symlink-loop input: %s%s" % (pr.stdout, pr.stderr))

    # publish_staged_file: missing source, pre-existing destination directory,
    # and injected cp/chmod/mv failures must fail closed and leave no temp.
    src = root / "publish-src.txt"
    src.write_text("NEW-CONTENT\n", encoding="utf-8")
    pr = bash("publish_staged_file %s %s" % (
        q(root / "publish-missing-src.txt"), q(root / "pub-missing" / "out.csv")))
    probe(pr.returncode != 0 and "missing or not a regular file" in pr.stderr,
          "missing staged source was accepted: %s%s" % (pr.stdout, pr.stderr))
    dest_dir = root / "publish-dest-dir"
    dest_dir.mkdir(parents=True, exist_ok=True)
    keep = dest_dir / "keep.txt"
    keep.write_text("KEEP\n", encoding="utf-8")
    pr = bash("publish_staged_file %s %s" % (q(src), q(dest_dir)))
    probe(pr.returncode != 0 and "not a regular file" in pr.stderr
          and keep.is_file()
          and not list(dest_dir.glob(".publish.*"))
          and not list(dest_dir.glob(".*.publish.*")),
          "destination-directory publish did not fail cleanly: %s%s files=%r" % (
              pr.stdout, pr.stderr, sorted(x.name for x in dest_dir.iterdir())))

    for tool in ("cp", "chmod", "mv"):
        wbin = root / ("badbin-" + tool)
        wbin.mkdir(parents=True, exist_ok=True)
        wrapper = wbin / tool
        wrapper.write_text("#!/bin/sh\nexit 1\n", encoding="utf-8")
        os.chmod(str(wrapper), 0o755)
        pdir = root / ("pub-fail-" + tool)
        pdir.mkdir(parents=True, exist_ok=True)
        env = os.environ.copy()
        env["PATH"] = str(wbin) + os.pathsep + env.get("PATH", "")
        pr = bash("publish_staged_file %s %s" % (q(src), q(pdir / "out.csv")), env=env)
        remaining = sorted(x.name for x in pdir.iterdir())
        probe(pr.returncode != 0 and "ERROR:" in pr.stderr and not remaining,
              "publish %s failure did not fail cleanly/no-temp: rc=%d files=%r err=%s" % (
                  tool, pr.returncode, remaining, pr.stderr[-300:]))

    pdir_ok = root / "pub-ok"
    dest_ok = pdir_ok / "out.csv"
    pr = bash("publish_staged_file %s %s" % (q(src), q(dest_ok)))
    probe(pr.returncode == 0 and dest_ok.read_text(encoding="utf-8") == "NEW-CONTENT\n"
          and (dest_ok.stat().st_mode & 0o777) == 0o644
          and sorted(x.name for x in pdir_ok.iterdir()) == ["out.csv"],
          "successful publish wrong content/mode/temp: rc=%d files=%r" % (
              pr.returncode, sorted(x.name for x in pdir_ok.iterdir())))


def test_success(suite, inst):
    suite.prepare_inputs(inst, "success")
    outs = inst["outputs"]
    # stale regular files and stale markers must be cleared/replaced on rerun
    for p in outs:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_OUTPUT\n", encoding="utf-8")
        write_marker(p, "stale marker")
    env = suite.success_env(inst)
    proc, rec = suite.run_instance(inst, extra_env=env)
    check(proc.returncode == 0, "%s success shell failed: %s%s" % (
        inst["name"], proc.stdout, proc.stderr))
    for p in outs:
        if not check(p.is_file() and p.stat().st_size > 0,
                     "%s success output missing/empty: %s" % (inst["name"], p)):
            continue
        if p.suffix == ".png":
            check_png(p, "%s success output" % inst["name"])
        check("STALE_OUTPUT" not in p.read_text(encoding="utf-8", errors="ignore"),
              "%s success did not replace stale output %s" % (inst["name"], p))
    assert_no_markers(outs, inst["name"])
    check_success_argv(suite, inst, rec, proc)
    prefix = suite.scratch_prefix(inst["command"])
    check(not suite.scratch_dirs(prefix),
          "%s left scratch dirs %r" % (inst["name"], suite.scratch_dirs(prefix)))
    if rec and rec.get("tmpdir"):
        check(not Path(rec["tmpdir"]).exists(),
              "%s success scratch TMPDIR still exists: %s" % (inst["name"], rec["tmpdir"]))
    kind = inst["kind"]
    outs_ok = all(p.is_file() and p.stat().st_size > 0 for p in outs)
    if kind == "region_motif" and outs_ok:
        assert_region_success_content(inst)
    elif kind == "process_results":
        if suite.has_pandas:
            if outs_ok:
                assert_process_content(inst)
            STATS["real_python"] += 1
        else:
            STATS["stub_fallbacks"] += 1
    elif kind == "rcis":
        if suite.real_r_rcis:
            log_path = suite.records / ("rcis-log-%s-%s.txt" % (inst["region"], suite.counter))
            # rerun with a dedicated parameter log to assert exact stub call args
            env2 = dict(env)
            env2["STUB_RCISTARGET_LOG"] = str(log_path)
            proc2, rec2 = suite.run_instance(inst, extra_env=env2)
            check(proc2.returncode == 0, "%s RcisTarget logged rerun failed: %s%s" % (
                inst["name"], proc2.stdout, proc2.stderr))
            if outs_ok:
                assert_rcis_content(inst, suite, log_path)
            STATS["real_r_rcis"] += 1
        else:
            STATS["stub_fallbacks"] += 1
    elif kind in ("aggregate_pyci", "aggregate_rcis"):
        if suite.has_pandas:
            if outs_ok:
                assert_aggregate_content(inst)
            STATS["real_python"] += 1
        else:
            STATS["stub_fallbacks"] += 1
    elif kind in ("plot_pyci", "plot_rcis", "visualize_pyci", "visualize_rcis"):
        if suite.real_r_plot:
            STATS["real_r_plot"] += 1
        else:
            STATS["stub_fallbacks"] += 1
    STATS["success"] += 1


def test_missing_input(suite, inst):
    suite.prepare_inputs(inst, "success")
    missing = inst["inputs"][0].parent / ("missing_" + inst["inputs"][0].name)
    missing.parent.mkdir(parents=True, exist_ok=True)
    remove_any(missing)
    old = str(inst["inputs"][0])
    check(old in inst["command"],
          "%s rendered shell does not contain input path %r" % (inst["name"], old))
    cmd = inst["command"].replace(old, str(missing))
    env = suite.success_env(inst)
    proc, _ = suite.run_instance(inst, command=cmd, extra_env=env)
    check(proc.returncode != 0, "%s missing-input run unexpectedly succeeded" % inst["name"])
    assert_outputs_absent(inst["outputs"], "%s missing-input" % inst["name"])
    STATS["failures"] += 1


def test_tool_failures(suite, inst):
    kind = inst["kind"]
    suite.prepare_inputs(inst, "success")
    # 1. tool nonzero exit
    env = {"STUB_TOOL_FAIL": "1"}
    if kind == "region_motif":
        env = {"STUB_PYCISTARGET_MODE": "fail"}
    clear_declared(inst["outputs"])
    proc, _ = suite.run_instance(inst, extra_env=env)
    check(proc.returncode != 0, "%s tool-failure run unexpectedly succeeded" % inst["name"])
    assert_outputs_absent(inst["outputs"], "%s tool-failure" % inst["name"])
    STATS["failures"] += 1
    # 2. tool exits 0 without producing outputs
    clear_declared(inst["outputs"])
    proc, _ = suite.run_instance(inst, extra_env=suite.noop_env(inst))
    check(proc.returncode != 0, "%s missing-output run unexpectedly succeeded" % inst["name"])
    assert_outputs_absent(inst["outputs"], "%s missing-output" % inst["name"])
    STATS["failures"] += 1
    # 3. each declared output is rejected when empty/unmarked
    for idx in range(1, len(inst["outputs"]) + 1):
        clear_declared(inst["outputs"])
        proc, _ = suite.run_instance(inst, extra_env=suite.touch_env(inst, idx))
        check(proc.returncode != 0,
              "%s empty-output index %d unexpectedly accepted" % (inst["name"], idx))
        if kind in STAGED_KINDS:
            assert_outputs_absent(inst["outputs"],
                                  "%s empty-output index %d" % (inst["name"], idx))
        else:
            selected = inst["outputs"][idx - 1]
            check(selected.exists() and selected.stat().st_size == 0
                  and not marker(selected).exists(),
                  "%s empty-output index %d did not leave an unmarked zero-byte file at %s" % (
                      inst["name"], idx, selected))
        STATS["failures"] += 1


def test_stale_shapes(suite, inst):
    kind = inst["kind"]
    for shape in ("directory", "symlink"):
        suite.prepare_inputs(inst, "success")
        clear_declared(inst["outputs"])
        sentinels = []
        for idx, p in enumerate(inst["outputs"]):
            p.parent.mkdir(parents=True, exist_ok=True)
            mk = marker(p)
            mk.parent.mkdir(parents=True, exist_ok=True)
            if shape == "directory":
                p.mkdir(parents=True, exist_ok=True)
                (p / "stale.txt").write_text("STALE_DIR\n", encoding="utf-8")
                mk.mkdir(parents=True, exist_ok=True)
                (mk / "stale_marker.txt").write_text("STALE_MARKER_DIR\n",
                                                     encoding="utf-8")
            else:
                tgt = suite.sentinels / ("target-%s-%s-%d" % (inst["name"], shape, idx))
                mtgt = suite.sentinels / ("marker-%s-%s-%d" % (inst["name"], shape, idx))
                tgt.write_text("SENTINEL_TARGET\n", encoding="utf-8")
                mtgt.write_text("SENTINEL_MARKER_TARGET\n", encoding="utf-8")
                os.symlink(str(tgt), str(p))
                os.symlink(str(mtgt), str(mk))
                sentinels.extend([tgt, mtgt])
        proc, _ = suite.run_instance(inst, extra_env=suite.noop_env(inst))
        check(proc.returncode != 0,
              "%s stale-%s run unexpectedly succeeded" % (inst["name"], shape))
        for p in inst["outputs"]:
            check(not os.path.lexists(str(p)),
                  "%s stale-%s output not cleared: %s" % (inst["name"], shape, p))
            check(not os.path.lexists(str(marker(p))),
                  "%s stale-%s marker not cleared: %s" % (inst["name"], shape, marker(p)))
        if shape == "symlink":
            for s in sentinels:
                check(s.is_file() and s.stat().st_size > 0,
                      "%s stale-symlink clearing followed/deleted target %s" % (
                          inst["name"], s))
        STATS["stale_shapes"] += 1


def test_guard_collision(suite, inst):
    suite.prepare_inputs(inst, "success")
    clear_declared(inst["outputs"])
    sentinel = "DO-NOT-REMOVE-SENTINEL\n"
    for p in inst["outputs"]:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(sentinel, encoding="utf-8")
        write_marker(p, "DO-NOT-REMOVE-MARKER")
    old = str(inst["inputs"][0])
    new = str(inst["outputs"][0])
    check(old in inst["command"], "%s guard test cannot find input path in command" % inst["name"])
    cmd = inst["command"].replace(old, new)
    proc, rec = suite.run_instance(inst, command=cmd, extra_env=suite.success_env(inst))
    check(proc.returncode != 0, "%s input=output collision unexpectedly succeeded" % inst["name"])
    text = proc.stdout + proc.stderr
    check("lies inside declared output path" in text,
          "%s guard error message missing: %s" % (inst["name"], text[-400:]))
    for p in inst["outputs"]:
        check(p.is_file() and p.read_text(encoding="utf-8") == sentinel,
              "%s guard mutated declared output %s before refusing" % (inst["name"], p))
        mk = marker(p)
        check(mk.is_file() and "DO-NOT-REMOVE-MARKER" in mk.read_text(encoding="utf-8"),
              "%s guard mutated marker %s before refusing" % (inst["name"], mk))
    check(rec is None, "%s tool ran despite input-inside-output guard" % inst["name"])
    STATS["guards"] += 1


def test_process_edges_and_corruption(suite, inst):
    suite.prepare_inputs(inst, "zero_rows")
    outs = inst["outputs"]
    clear_declared(outs)
    proc, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
    check(proc.returncode == 0, "%s zero-row process_results failed: %s%s" % (
        inst["name"], proc.stdout, proc.stderr))
    for p in outs:
        check(p.is_file() and p.stat().st_size > 0 and marker_valid(p),
              "%s zero-row output not marked header-only: %s" % (inst["name"], p))
        check("stale" not in p.read_text(encoding="utf-8").lower(),
              "%s zero-row output contains stale content" % inst["name"])
    check("Direct_annot" in outs[0].read_text(encoding="utf-8"),
          "%s zero-row motif CSV lost header" % inst["name"])
    suite.prepare_inputs(inst, "success")
    proc2, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
    check(proc2.returncode == 0, "%s nonempty rerun failed: %s%s" % (
        inst["name"], proc2.stdout, proc2.stderr))
    assert_no_markers(outs, inst["name"] + " rerun")
    assert_process_content(inst)
    STATS["edges"] += 1
    suite.prepare_inputs(inst, "corrupt")
    clear_declared(outs)
    proc3, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
    check(proc3.returncode != 0, "%s corrupt HDF5 accepted" % inst["name"])
    assert_outputs_absent(outs, inst["name"] + " corrupt")
    STATS["failures"] += 1
    suite.prepare_inputs(inst, "zero_byte")
    clear_declared(outs)
    proc4, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
    check(proc4.returncode != 0, "%s zero-byte HDF5 accepted" % inst["name"])
    assert_outputs_absent(outs, inst["name"] + " zero-byte")
    STATS["failures"] += 1


def test_rcis_edges_and_corruption(suite, inst):
    suite.prepare_inputs(inst, "zero_rows")
    out = inst["outputs"][0]
    clear_declared(inst["outputs"])
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_OUTPUT\n", encoding="utf-8")
    write_marker(out, "stale marker")
    proc, _ = suite.run_instance(inst, extra_env={
        "STUB_RCISTARGET_MODE": "zero_rows"})
    check(proc.returncode == 0, "%s RcisTarget zero-row branch failed: %s%s" % (
        inst["name"], proc.stdout, proc.stderr))
    check(out.is_file() and out.stat().st_size > 0 and marker_valid(out)
          and "STALE_OUTPUT" not in out.read_text(encoding="utf-8"),
          "%s RcisTarget zero-row output not marked header-only" % inst["name"])
    suite.prepare_inputs(inst, "success")
    proc2, _ = suite.run_instance(inst, extra_env={})
    check(proc2.returncode == 0, "%s RcisTarget nonempty rerun failed: %s%s" % (
        inst["name"], proc2.stdout, proc2.stderr))
    check(not marker(out).exists(), "%s RcisTarget rerun left stale empty marker" % inst["name"])
    STATS["edges"] += 1
    for variant in ("empty_genes_marked", "empty_background_marked", "no_overlap"):
        suite.prepare_inputs(inst, variant)
        clear_declared(inst["outputs"])
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("STALE_OUTPUT\n", encoding="utf-8")
        write_marker(out, "stale marker")
        p, _ = suite.run_instance(inst, extra_env={})
        check(p.returncode == 0, "%s RcisTarget %s branch failed: %s%s" % (
            inst["name"], variant, p.stdout, p.stderr))
        check(out.is_file() and out.stat().st_size == 0 and marker_valid(out),
              "%s RcisTarget %s did not publish marked zero-byte output" % (
                  inst["name"], variant))
        STATS["edges"] += 1
    suite.prepare_inputs(inst, "bare_genes")
    clear_declared(inst["outputs"])
    p_bare, _ = suite.run_instance(inst, extra_env={})
    check(p_bare.returncode != 0, "%s RcisTarget accepted bare zero-byte genes" % inst["name"])
    assert_outputs_absent(inst["outputs"], inst["name"] + " bare genes")
    STATS["failures"] += 1
    suite.prepare_inputs(inst, "success")
    clear_declared(inst["outputs"])
    p_fail, _ = suite.run_instance(inst, extra_env={"STUB_RCISTARGET_FAIL": "1"})
    check(p_fail.returncode != 0, "%s RcisTarget cisTarget exception did not fail" % inst["name"])
    assert_outputs_absent(inst["outputs"], inst["name"] + " cisTarget failure")
    check("ERROR" in (p_fail.stdout + p_fail.stderr).upper(),
          "%s RcisTarget failure lacks diagnostics" % inst["name"])
    STATS["failures"] += 1


def test_plot_edges_and_corruption(suite, inst):
    out = inst["outputs"][0]
    suite.prepare_inputs(inst, "marked_empty")
    clear_declared(inst["outputs"])
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("STALE_OUTPUT\n", encoding="utf-8")
    write_marker(out, "stale marker")
    proc, _ = suite.run_instance(inst, extra_env={})
    check(proc.returncode == 0, "%s plot marked-empty branch failed: %s%s" % (
        inst["name"], proc.stdout, proc.stderr))
    check_png(out, "%s marked-empty plot" % inst["name"])
    check("STALE_OUTPUT" not in out.read_text(encoding="utf-8", errors="ignore"),
          "%s marked-empty plot left stale output" % inst["name"])
    STATS["edges"] += 1
    for variant in ("malformed", "bare_zero"):
        suite.prepare_inputs(inst, variant)
        clear_declared(inst["outputs"])
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("STALE_OUTPUT\n", encoding="utf-8")
        write_marker(out, "stale marker")
        p, _ = suite.run_instance(inst, extra_env={})
        check(p.returncode != 0, "%s plot accepted %s input" % (inst["name"], variant))
        assert_outputs_absent(inst["outputs"], "%s plot %s" % (inst["name"], variant))
        STATS["failures"] += 1


def test_visualize_edges_and_corruption(suite, inst):
    outs = inst["outputs"]
    suite.prepare_inputs(inst, "marked_empty")
    clear_declared(outs)
    for p in outs:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_OUTPUT\n", encoding="utf-8")
        write_marker(p, "stale marker")
    proc, _ = suite.run_instance(inst, extra_env={})
    check(proc.returncode == 0, "%s visualize marked-empty branch failed: %s%s" % (
        inst["name"], proc.stdout, proc.stderr))
    for p in outs:
        check_png(p, "%s marked-empty summary" % inst["name"])
    STATS["edges"] += 1
    for variant in ("single_query", "no_sig"):
        suite.prepare_inputs(inst, variant)
        clear_declared(outs)
        p, _ = suite.run_instance(inst, extra_env={})
        check(p.returncode == 0, "%s visualize %s branch failed: %s%s" % (
            inst["name"], variant, p.stdout, p.stderr))
        for o in outs:
            check_png(o, "%s visualize %s" % (inst["name"], variant))
        STATS["edges"] += 1
    for variant in ("malformed", "bare_zero", "header_only"):
        suite.prepare_inputs(inst, variant)
        clear_declared(outs)
        for p in outs:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("STALE_OUTPUT\n", encoding="utf-8")
            write_marker(p, "stale marker")
        p, _ = suite.run_instance(inst, extra_env={})
        check(p.returncode != 0, "%s visualize accepted %s input" % (inst["name"], variant))
        assert_outputs_absent(outs, "%s visualize %s" % (inst["name"], variant))
        STATS["failures"] += 1


def test_aggregate_edges_and_corruption(suite, inst):
    outs = inst["outputs"]
    suite.prepare_inputs(inst, "all_marked_empty")
    clear_declared(outs)
    for p in outs:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_OUTPUT\n", encoding="utf-8")
        write_marker(p, "stale marker")
    proc, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
    check(proc.returncode == 0, "%s aggregate all-empty branch failed: %s%s" % (
        inst["name"], proc.stdout, proc.stderr))
    for p in outs:
        check(p.is_file() and p.stat().st_size == 0 and marker_valid(p),
              "%s aggregate all-empty output not marked zero-byte: %s" % (inst["name"], p))
    suite.prepare_inputs(inst, "success")
    proc2, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
    check(proc2.returncode == 0, "%s aggregate nonempty rerun failed: %s%s" % (
        inst["name"], proc2.stdout, proc2.stderr))
    assert_no_markers(outs, inst["name"] + " rerun")
    assert_aggregate_content(inst)
    STATS["edges"] += 1
    failure_variants = ["unmarked_zero", "header_only"]
    if inst["kind"] == "aggregate_pyci":
        failure_variants.extend(["missing_side", "side_bare_zero",
                                 "side_header_only"])
    for variant in failure_variants:
        suite.prepare_inputs(inst, variant)
        clear_declared(outs)
        p, _ = suite.run_instance(inst, extra_env=suite.success_env(inst))
        check(p.returncode != 0, "%s aggregate accepted %s input" % (inst["name"], variant))
        assert_outputs_absent(outs, "%s aggregate %s" % (inst["name"], variant))
        STATS["failures"] += 1


def mutation_record(suite, detected, msg):
    STATS["mutations"] += 1
    if detected:
        STATS["mutations_detected"] += 1
    else:
        check(False, msg)


def test_mutations(suite, inst):
    kind = inst["kind"]
    # guard mutation: stripping guard lines lets collision clear/overwrite sentinel
    suite.prepare_inputs(inst, "success")
    clear_declared(inst["outputs"])
    sentinel = "DO-NOT-REMOVE-SENTINEL\n"
    for p in inst["outputs"]:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(sentinel, encoding="utf-8")
        write_marker(p, "DO-NOT-REMOVE-MARKER")
    old = str(inst["inputs"][0])
    new = str(inst["outputs"][0])
    collision = inst["command"].replace(old, new)
    mutant = strip_lines(collision, "guard_input_inside_output")
    proc, _ = suite.run_instance(inst, command=mutant,
                                 extra_env=suite.success_env(inst, force_fake=True))
    intact = all(p.is_file() and p.read_text(encoding="utf-8") == sentinel
                 for p in inst["outputs"])
    mutation_record(suite, not intact,
                    "%s guard mutation was not detected (sentinels intact)" % inst["name"])

    # clear mutation: stripping clear lines leaves stale outputs/markers behind
    clear_declared(inst["outputs"])
    for p in inst["outputs"]:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("STALE_OUTPUT\n", encoding="utf-8")
        write_marker(p, "stale marker")
    mutant = strip_lines(inst["command"], "clear_declared_output")
    env = suite.noop_env(inst)
    env["STUB_TOOL_FAKE_SUCCESS"] = "0"
    proc, _ = suite.run_instance(inst, command=mutant, extra_env=env)
    leftover = any(os.path.lexists(str(p)) or os.path.lexists(str(marker(p)))
                   for p in inst["outputs"])
    mutation_record(suite, leftover,
                    "%s clear mutation was not detected (stale outputs gone)" % inst["name"])

    # validate mutation: stripping validation accepts empty unmarked outputs
    clear_declared(inst["outputs"])
    mutant = strip_lines(inst["command"], "validate_declared_output")
    touch_env = suite.touch_env(inst, 0 if kind != "region_motif" else 1)
    env = suite.success_env(inst, force_fake=True)
    env.update(touch_env)
    proc, _ = suite.run_instance(inst, command=mutant, extra_env=env)
    mutation_record(suite, proc.returncode == 0,
                    "%s validate mutation was not detected (rc=%d): %s%s" % (
                        inst["name"], proc.returncode, proc.stdout, proc.stderr))

    # trap mutation: stripping trap leaves the per-rule scratch dir behind
    clear_declared(inst["outputs"])
    mutant = strip_lines(inst["command"], "trap cleanup EXIT")
    env = suite.success_env(inst, force_fake=True)
    proc, rec = suite.run_instance(inst, command=mutant, extra_env=env)
    leaked = bool(rec and rec.get("tmpdir") and Path(rec["tmpdir"]).exists())
    if not leaked:
        prefix = suite.scratch_prefix(inst["command"])
        leaked = bool(suite.scratch_dirs(prefix))
    mutation_record(suite, leaked and proc.returncode == 0,
                    "%s trap mutation was not detected (rc=%d leaked=%r)" % (
                        inst["name"], proc.returncode, leaked))
    if rec and rec.get("tmpdir") and Path(rec["tmpdir"]).exists():
        shutil.rmtree(rec["tmpdir"], ignore_errors=True)

    # publish mutation: staged rules must not report success/missing outputs when
    # publish_staged_file lines are removed
    if kind in STAGED_KINDS:
        clear_declared(inst["outputs"])
        mutant = strip_lines(inst["command"], "publish_staged_file")
        env = suite.success_env(inst, force_fake=True)
        proc, _ = suite.run_instance(inst, command=mutant, extra_env=env)
        produced = all(p.is_file() and p.stat().st_size > 0 for p in inst["outputs"])
        mutation_record(suite, not (proc.returncode == 0 and produced),
                        "%s publish mutation was not detected (rc=%d produced=%r)" % (
                            inst["name"], proc.returncode, produced))


def test_instance(suite, inst):
    STATS["instances"] += 1
    print("INFO: %s [%s] inputs=%d outputs=%d" % (
        inst["name"], inst["kind"], len(inst["inputs"]), len(inst["outputs"])))
    test_success(suite, inst)
    test_missing_input(suite, inst)
    test_tool_failures(suite, inst)
    test_stale_shapes(suite, inst)
    test_guard_collision(suite, inst)
    kind = inst["kind"]
    if kind == "process_results":
        if suite.has_pandas:
            test_process_edges_and_corruption(suite, inst)
        else:
            skip("%s: pandas unavailable; script-level empty/corrupt branches skipped" % inst["name"])
    elif kind == "rcis":
        if suite.real_r_rcis:
            test_rcis_edges_and_corruption(suite, inst)
        else:
            skip("%s: real R/RcisTarget stub unavailable; script-level empty/failure branches skipped" % inst["name"])
    elif kind in ("plot_pyci", "plot_rcis"):
        if suite.real_r_plot:
            test_plot_edges_and_corruption(suite, inst)
        else:
            skip("%s: real R plotting unavailable; script-level empty/malformed branches skipped" % inst["name"])
    elif kind in ("aggregate_pyci", "aggregate_rcis"):
        if suite.has_pandas:
            test_aggregate_edges_and_corruption(suite, inst)
        else:
            skip("%s: pandas unavailable; script-level empty/corrupt branches skipped" % inst["name"])
    elif kind in ("visualize_pyci", "visualize_rcis"):
        if suite.real_r_plot:
            test_visualize_edges_and_corruption(suite, inst)
        else:
            skip("%s: real R plotting unavailable; script-level empty/single/no-sig branches skipped" % inst["name"])
    test_mutations(suite, inst)


def main():
    oxo = os.environ.get("OXO") or shutil.which("oxo-flow")
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; rendered gated-shell tests skipped")
        return 0
    oxo = shutil.which(oxo) or oxo
    if not Path(oxo).exists():
        print("SKIP: oxo-flow binary not found at %s" % oxo)
        return 0
    suite = Suite(oxo)
    try:
        test_result_shell_helpers(suite)
        if not suite.instances:
            check(False, "no gated instances rendered")
        for inst in suite.instances:
            test_instance(suite, inst)
    finally:
        try:
            suite.td.cleanup()
        except Exception:
            pass
    if ERRORS:
        print("gated rendered-shell checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("gated rendered-shell checks PASS: %s" % json.dumps(STATS, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
