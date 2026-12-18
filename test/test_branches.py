#!/usr/bin/env python3
"""Executed branch tests for gated/optional enrichment paths and the
LOLA/RcisTarget/pycisTarget scripts.

Tools/libraries that are too heavy to install in CI are replaced by minimal
stubs (base-R packages or Python modules) plus tiny fixtures, so every branch
runs the real rule script/command. Engine plan tests for the gated branches
live in test/check_static.py / test/test_gated_engine.py.
"""
import csv
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = ROOT / "scripts"
ERRORS = []


def err(msg):
    ERRORS.append(msg)
    print("FAIL: %s" % msg)


def check(cond, msg):
    if not cond:
        err(msg)
    return cond


def run(cmd, env=None):
    return subprocess.run(cmd, cwd=str(ROOT), env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def r_toolchain():
    """Return (Rscript, R) paths or (None, None)."""
    rscript = shutil.which("Rscript")
    rbin = shutil.which("R")
    if rscript and rbin:
        return rscript, rbin
    return None, None


STUB_DESCRIPTION = """Package: {name}
Version: 0.0.1
Title: Offline test stub
Description: Minimal stub package for offline workflow script tests.
License: MIT
Author: Test <test@example.com>
Maintainer: Test <test@example.com>
"""


def install_stub_package(tmp, lib, name, exports, code):
    src = Path(tmp) / "src" / name
    (src / "R").mkdir(parents=True, exist_ok=True)
    (src / "DESCRIPTION").write_text(STUB_DESCRIPTION.format(name=name), encoding="utf-8")
    (src / "NAMESPACE").write_text("".join("export(%s)\n" % e for e in exports), encoding="utf-8")
    (src / "R" / "stub.R").write_text(code, encoding="utf-8")
    _, rbin = r_toolchain()
    p = run([rbin, "CMD", "INSTALL", "--no-docs", "--no-help",
             "--library=" + str(lib), str(src)])
    check(p.returncode == 0, "failed to install stub R package %s: %s%s" % (name, p.stdout, p.stderr))


LOLA_STUB_R = r'''
readBed <- function(path) list(path = path)
loadRegionDB <- function(path) list(path = path)
runLOLA <- function(query, background, db, cores = 1) {
  if (identical(Sys.getenv("STUB_LOLA_MODE"), "no_odds")) {
    return(data.frame(
      description = c("d1", "d2"), cellType = c("c1", "c2"),
      antibody = c("a1", "a2"), filename = c("f1", "f2"),
      pValueLog = c(2, 1), support = c(15, 5), b = c(5, 10),
      c = c(20, 10), d = c(60, 80), stringsAsFactors = FALSE))
  }
  data.frame(
    description = c("d1", "d2"), cellType = c("c1", "c2"),
    antibody = c("a1", "a2"), filename = c("f1", "f2"),
    pValueLog = c(2, 1), support = c(15, 5), b = c(5, 10),
    c = c(20, 10), d = c(60, 80), oddsRatio = c(8.76375, 2),
    stringsAsFactors = FALSE)
}
'''

RCISTARGET_STUB_R = r'''
importRankings <- function(database_path, columns) list(columns = columns)
reRank <- function(x) x
getRanking <- function(x) {
  df <- data.frame(features = c("motif_a", "motif_b"), stringsAsFactors = FALSE)
  for (g in x$columns) df[[g]] <- c(0.1, 0.2)
  df
}
importAnnotations <- function(path, motifsInRanking) list(motifs = motifsInRanking)
cisTarget <- function(geneSets, motifRankings, motifAnnot, motifAnnot_highConfCat,
                      motifAnnot_lowConfCat, highlightTFs = NULL, nesThreshold = 3,
                      aucMaxRank = 100, geneErnMethod = "aprox",
                      geneErnMaxRank = 5000, nCores = 1, verbose = TRUE) {
  if (identical(Sys.getenv("STUB_RCISTARGET_FAIL"), "1")) {
    stop("stub cistarget failure")
  }
  data.frame(
    motif = c("motif_a"), TF_highConf = c("TF1 (1)."), AUC = c(0.1),
    NES = c(4), nEnrGenes = c(2), stringsAsFactors = FALSE)
}
'''

DATA_TABLE_STUB_R = r'''
fwrite <- function(x, file, ...) utils::write.csv(x, file, row.names = FALSE, quote = FALSE)
'''


def r_env(lib, extra=None):
    env = os.environ.copy()
    env["R_LIBS_USER"] = str(lib)
    if extra:
        env.update(extra)
    return env


def test_lola_script_branches():
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; LOLA script branch tests skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        lib = td / "lib"
        lib.mkdir()
        install_stub_package(td, lib, "LOLA",
                             ["readBed", "loadRegionDB", "runLOLA"], LOLA_STUB_R)
        install_stub_package(td, lib, "GenomicRanges", [], "")
        install_stub_package(td, lib, "data.table", ["fwrite"], DATA_TABLE_STUB_R)

        query = td / "query.bed"
        background = td / "background.bed"
        query.write_text("chr1\t0\t100\n", encoding="utf-8")
        background.write_text("chr1\t200\t300\n", encoding="utf-8")
        script = str(SCRIPTS / "region_enrichment_analysis_LOLA.R")
        result = td / "out.csv"
        args = [rscript, script, str(query), str(background), str(td), str(result),
                "LOLACore", "hg38", "Bcell"]

        p = run(args, env=r_env(lib))
        check(p.returncode == 0, "LOLA success branch failed: %s%s" % (p.stdout, p.stderr))
        rows = []
        if result.exists() and result.stat().st_size > 0:
            with open(result, newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
        check(len(rows) == 2, "LOLA success branch did not emit 2 rows (got %d)" % len(rows))
        if len(rows) == 2:
            check(abs(float(rows[0]["oddsRatio"]) - 8.76375) < 1e-3,
                  "LOLA output oddsRatio was not preserved: %r" % rows[0].get("oddsRatio"))
            check(abs(float(rows[1]["oddsRatio"]) - 2.0) < 1e-6,
                  "LOLA output row 2 oddsRatio wrong: %r" % rows[1].get("oddsRatio"))
            check(abs(float(rows[0]["pValue"]) - 0.01) < 1e-9 and
                  abs(float(rows[1]["pValue"]) - 0.1) < 1e-9,
                  "LOLA pValue conversion wrong")
            check(abs(float(rows[0]["qValue"]) - 0.02) < 1e-9 and
                  abs(float(rows[1]["qValue"]) - 0.1) < 1e-9,
                  "LOLA BH qValue wrong")
            check(abs(float(rows[0]["oddsRatio"]) - 5 / 20) > 1,
                  "LOLA oddsRatio unexpectedly equals b/c")

        # empty query / empty background early exits truncate stale output
        empty = td / "empty.bed"
        empty.write_text("", encoding="utf-8")
        for label, q, bg in (("empty-query", empty, background),
                             ("empty-background", query, empty)):
            res = td / (label + ".csv")
            res.write_text("stale,row\n1,2\n", encoding="utf-8")
            p = run([rscript, script, str(q), str(bg), str(td), str(res),
                     "LOLACore", "hg38", "Bcell"], env=r_env(lib))
            check(p.returncode == 0 and res.exists() and res.stat().st_size == 0,
                  "LOLA %s early exit did not leave an empty output: %s%s" % (label, p.stdout, p.stderr))

        # missing oddsRatio column must fail closed
        res = td / "no_odds.csv"
        p = run([rscript, script, str(query), str(background), str(td), str(res),
                 "LOLACore", "hg38", "Bcell"],
                env=r_env(lib, {"STUB_LOLA_MODE": "no_odds"}))
        check(p.returncode != 0, "LOLA missing-oddsRatio guard did not exit nonzero")
        check(not res.exists(), "LOLA missing-oddsRatio guard created an output file")
        check("oddsRatio" in (p.stdout + p.stderr),
              "LOLA missing-oddsRatio guard lacks a clear message")


def test_rcistarget_script_branches():
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; RcisTarget script branch tests skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        lib = td / "lib"
        lib.mkdir()
        install_stub_package(td, lib, "RcisTarget",
                             ["importRankings", "reRank", "getRanking", "importAnnotations", "cisTarget"],
                             RCISTARGET_STUB_R)
        install_stub_package(td, lib, "data.table", ["fwrite"], DATA_TABLE_STUB_R)

        genes = td / "genes.txt"
        background = td / "background.txt"
        db = td / "rankings.feather"
        motif = td / "motifs.tbl"
        genes.write_text("GENE1\nGENE2\n", encoding="utf-8")
        background.write_text("GENE1\nGENE2\n", encoding="utf-8")
        db.write_text("stub-db\n", encoding="utf-8")
        motif.write_text("stub-motifs\n", encoding="utf-8")
        script = str(SCRIPTS / "gene_enrichment_analysis_RcisTarget.R")
        tail = ["Bcell", "directAnnotation,inferredBy_Orthology",
                "inferredBy_MotifSimilarity,inferredBy_MotifSimilarity_n_Orthology",
                "3", "0.05", "aprox", "5000", "1"]

        res = td / "out.csv"
        p = run([rscript, script, str(genes), str(background), str(db), str(motif), str(res)] + tail,
                env=r_env(lib))
        check(p.returncode == 0, "RcisTarget success branch failed: %s%s" % (p.stdout, p.stderr))
        text = res.read_text(encoding="utf-8") if res.exists() else ""
        check("motif_a (TF1)" in text, "RcisTarget description formatting wrong: %r" % text[:200])
        check("Bcell" in text, "RcisTarget output missing gene set name: %r" % text[:200])

        # empty query / empty background / zero overlap early exits -> empty output, exit 0
        empty = td / "empty.txt"
        empty.write_text("", encoding="utf-8")
        no_overlap = td / "no_overlap.txt"
        no_overlap.write_text("GENE_NOT_IN_DB\n", encoding="utf-8")
        for label, g, bg in (("empty-genes", empty, background),
                             ("empty-background", genes, empty),
                             ("zero-overlap", no_overlap, background)):
            out = td / (label + ".csv")
            out.write_text("stale,row\n1,2\n", encoding="utf-8")
            p = run([rscript, script, str(g), str(bg), str(db), str(motif), str(out)] + tail,
                    env=r_env(lib))
            check(p.returncode == 0 and out.exists() and out.stat().st_size == 0,
                  "RcisTarget %s path did not leave an empty output: %s%s" % (label, p.stdout, p.stderr))

        # cisTarget exception fails closed without fabricating a result
        out = td / "fail.csv"
        p = run([rscript, script, str(genes), str(background), str(db), str(motif), str(out)] + tail,
                env=r_env(lib, {"STUB_RCISTARGET_FAIL": "1"}))
        check(p.returncode != 0, "RcisTarget cisTarget error did not exit nonzero")
        check(not out.exists(), "RcisTarget cisTarget error fabricated an output file")
        check("error" in (p.stdout + p.stderr).lower(),
              "RcisTarget cisTarget error lacks diagnostics")


def test_process_results_pycisTarget_branches():
    script = str(SCRIPTS / "process_results_pycisTarget.py")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # 0-byte HDF5 fail-closed branch is stdlib-only
        empty = td / "empty.hdf5"
        empty.write_bytes(b"")
        outs = [td / "m.csv", td / "h.csv", td / "c.csv"]
        p = run([sys.executable, script, str(empty)] + [str(o) for o in outs] +
                ["REGION", "Direct_annot"])
        check(p.returncode != 0, "process_results_pycisTarget empty HDF5 did not fail")
        check(not any(o.exists() for o in outs),
              "process_results_pycisTarget empty HDF5 created outputs")

        if importlib.util.find_spec("pandas") is None:
            print("SKIP: pandas unavailable; process_results_pycisTarget success branch skipped")
            return
        stub = td / "pystub"
        (stub / "pycistarget").mkdir(parents=True)
        (stub / "pycistarget" / "__init__.py").write_text("", encoding="utf-8")
        (stub / "pycistarget" / "input_output.py").write_text(
            "import pandas as pd\n"
            "class _Group: pass\n"
            "def read_hdf5(path):\n"
            "    g = _Group()\n"
            "    g.motif_enrichment = pd.DataFrame(\n"
            "        {'Direct_annot': ['TF1'], 'AUC': [0.1], 'NES': [4.0], 'nEnrGenes': [2]},\n"
            "        index=pd.Index(['motif_a'], name='motif'))\n"
            "    g.motif_hits = {'database': [['db1']], 'region_set': [['r1']]}\n"
            "    g.cistromes = {'database': [['db1']], 'region_set': [['r1']]}\n"
            "    return {'REGION': g}\n",
            encoding="utf-8")
        hdf5 = td / "fake.hdf5"
        hdf5.write_text("stub-hdf5\n", encoding="utf-8")
        env = os.environ.copy()
        env["PYTHONPATH"] = str(stub) + os.pathsep + env.get("PYTHONPATH", "")
        outs = [td / "motif.csv", td / "hits.csv", td / "cistromes.csv"]
        p = run([sys.executable, script, str(hdf5)] + [str(o) for o in outs] +
                ["REGION", "Direct_annot"], env=env)
        check(p.returncode == 0, "process_results_pycisTarget success failed: %s%s" % (p.stdout, p.stderr))
        check(outs[0].exists() and "motif_a(TF1)" in outs[0].read_text(encoding="utf-8"),
              "process_results_pycisTarget motif CSV missing description")
        check(outs[1].exists() and "db1" in outs[1].read_text(encoding="utf-8"),
              "process_results_pycisTarget hits CSV missing data")
        check(outs[2].exists() and "db1" in outs[2].read_text(encoding="utf-8"),
              "process_results_pycisTarget cistromes CSV missing data")


def test_enrichment_plot_script_branches():
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; enrichment_plot.R branch tests skipped")
        return
    probe = run([rscript, "-e",
                 "cat(requireNamespace('ggplot2', quietly=TRUE) && "
                 "requireNamespace('data.table', quietly=TRUE))"])
    if probe.stdout.strip() != "TRUE":
        print("SKIP: R ggplot2/data.table unavailable; enrichment_plot.R rendering tests skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        lib = td / "lib"
        lib.mkdir()
        install_stub_package(td, lib, "svglite", [], "")
        env = os.environ.copy()
        prev = env.get("R_LIBS", "")
        env["R_LIBS"] = str(lib) + (os.pathsep + prev if prev else "")
        script = str(SCRIPTS / "enrichment_plot.R")

        def plot_csv(name, header, rows, tool, db, feature):
            inp = td / (name + ".csv")
            inp.write_text(header + "".join(rows), encoding="utf-8")
            out = td / (feature + "_" + db + ".png")
            p = run([rscript, script, str(inp), str(out), tool, db, feature,
                     "scripts/utils.R", "25"] + TOOL_COLUMNS[tool], env=env)
            return p, out

        p, out = plot_csv(
            "ora",
            "Term,Overlap,P_value,Adjusted_P_value,Odds_Ratio,Gene_set\n",
            ["Term A,10/100,0.001,0.01,4.0,DB\n",
             "Term B,5/10,0.01,0.02,2.0,DB\n"],
            "ORA_GSEApy", "DB", "Bcell")
        check(p.returncode == 0 and out.exists() and out.stat().st_size > 0,
              "enrichment_plot.R ORA success branch failed: %s%s" % (p.stdout, p.stderr))

        p, out = plot_csv(
            "preranked",
            "Term,Tag,NES,NOM_p_val,FDR_q_val,Gene_set\n",
            ["Pathway A,3/20,1.5,0.01,0.05,DB\n",
             "Pathway B,18/20,2.5,0.02,0.1,DB\n"],
            "preranked_GSEApy", "DB", "RNA")
        check(p.returncode == 0 and out.exists() and out.stat().st_size > 0,
              "enrichment_plot.R preranked Tag branch failed: %s%s" % (p.stdout, p.stderr))

        p, out = plot_csv(
            "pycis",
            "description,Motif_hits,AUC,NES,Gene_set\n",
            ["Motif 1,5,0.1,4.0,DB\n",
             "Motif 2,2,0.2,3.5,DB\n"],
            "pycisTarget", "DB", "ATAC")
        check(p.returncode == 0 and out.exists() and out.stat().st_size > 0,
              "enrichment_plot.R pycisTarget numeric branch failed: %s%s" % (p.stdout, p.stderr))

        # empty file and header-only branches produce message plots
        for label, content in (("empty", ""),
                               ("header-only", "Term,Overlap,P_value,Adjusted_P_value,Odds_Ratio,Gene_set\n")):
            inp = td / (label + ".csv")
            inp.write_text(content, encoding="utf-8")
            out = td / ("MsgBcell_DB.png")
            if out.exists():
                out.unlink()
            p = run([rscript, script, str(inp), str(out), "ORA_GSEApy", "DB", "MsgBcell",
                     "scripts/utils.R", "25"] + TOOL_COLUMNS["ORA_GSEApy"], env=env)
            check(p.returncode == 0 and out.exists() and out.stat().st_size > 0,
                  "enrichment_plot.R %s branch failed: %s%s" % (label, p.stdout, p.stderr))

        # malformed overlap fails closed instead of eval(parse()) coercion
        inp = td / "bad.csv"
        inp.write_text("Term,Overlap,P_value,Adjusted_P_value,Odds_Ratio,Gene_set\n"
                       "Term A,not-a-fraction,0.001,0.01,4.0,DB\n", encoding="utf-8")
        out = td / "BadBcell_DB.png"
        p = run([rscript, script, str(inp), str(out), "ORA_GSEApy", "DB", "BadBcell",
                 "scripts/utils.R", "25"] + TOOL_COLUMNS["ORA_GSEApy"], env=env)
        check(p.returncode != 0, "enrichment_plot.R malformed overlap did not fail closed")
        check(not out.exists(), "enrichment_plot.R malformed overlap created a plot")


TOOL_COLUMNS = {
    "ORA_GSEApy": ["P_value", "Adjusted_P_value", "Odds_Ratio", "Overlap", "Term"],
    "preranked_GSEApy": ["NOM_p_val", "FDR_q_val", "NES", "Tag", "Term"],
    "pycisTarget": ["AUC", "NES", "NES", "Motif_hits", "description"],
}


def main():
    for t in (test_lola_script_branches,
              test_rcistarget_script_branches,
              test_process_results_pycisTarget_branches,
              test_enrichment_plot_script_branches):
        t()
    if ERRORS:
        print("branch checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("branch checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
