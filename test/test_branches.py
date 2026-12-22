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
import re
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


def marker(path):
    return Path(str(path) + ".empty")


def write_marker(path, reason="test legitimate empty"):
    Path(str(path) + ".empty").write_text(
        "oxo-flow-enrichment: legitimate empty result\nreason: %s\n" % reason,
        encoding="utf-8")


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
loadRegionDB <- function(path, useCache = TRUE) {
  log <- Sys.getenv("STUB_LOLA_LOG")
  if (nzchar(log)) cat(sprintf("path=%s useCache=%s\n", normalizePath(path), useCache), file = log, append = TRUE)
  # Real LOLA 1.32 writes sizes.txt regardless of useCache (and simpleCache
  # *_files.RData when useCache=TRUE / annotation default), so write into the
  # path handed by the script. This fails if the script hands the read-only DB.
  writeLines("sizes", file.path(path, "sizes.txt"))
  if (isTRUE(useCache)) {
    writeLines("cache", file.path(path, "simplecache.rds"))
    Sys.sleep(0.2)
  }
  list(path = path, useCache = useCache)
}
runLOLA <- function(query, background, db, cores = 1) {
  if (identical(Sys.getenv("STUB_LOLA_MODE"), "zero_rows")) {
    return(data.frame(
      description = character(0), cellType = character(0),
      antibody = character(0), filename = character(0),
      pValueLog = numeric(0), support = integer(0), b = integer(0),
      c = integer(0), d = integer(0), oddsRatio = numeric(0),
      stringsAsFactors = FALSE))
  }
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
  if (identical(Sys.getenv("STUB_RCISTARGET_MODE"), "zero_rows")) {
    return(data.frame(
      motif = character(0), TF_highConf = character(0), AUC = numeric(0),
      NES = numeric(0), nEnrGenes = integer(0), stringsAsFactors = FALSE))
  }
  data.frame(
    motif = c("motif_a"), TF_highConf = c("TF1 (1)."), AUC = c(0.1),
    NES = c(4), nEnrGenes = c(2), stringsAsFactors = FALSE)
}
'''

DATA_TABLE_STUB_R = r'''
fwrite <- function(x, file, ...) utils::write.csv(x, file, row.names = FALSE, quote = TRUE)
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
        def make_lola_db(path):
            (path / "all_regions" / "regions").mkdir(parents=True, exist_ok=True)
            return path

        dbdir = make_lola_db(td / "LOLACore")
        log = td / "lola.log"
        result = td / "out.csv"
        args = [rscript, script, str(query), str(background), str(dbdir), str(result),
                "LOLACore", "hg38", "Bcell"]

        p = run(args, env=r_env(lib, {"STUB_LOLA_LOG": str(log)}))
        check(p.returncode == 0, "LOLA success branch failed: %s%s" % (p.stdout, p.stderr))
        rows = []
        if result.exists() and result.stat().st_size > 0:
            with open(result, newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
        check(len(rows) == 2, "LOLA success branch did not emit 2 rows (got %d)" % len(rows))
        log_text = log.read_text(encoding="utf-8") if log.exists() else ""
        check(log.exists() and "useCache=FALSE" in log_text,
              "LOLA loadRegionDB did not disable simpleCache (useCache=FALSE)")
        check(log.exists() and str(dbdir.resolve()) not in log_text
              and "lola-db-scratch-" in log_text,
              "LOLA did not load from a per-process scratch DB: %r" % log_text)
        check(not (dbdir / "simplecache.rds").exists() and not (dbdir / "sizes.txt").exists(),
              "LOLA success branch wrote cache/sizes into the reference database")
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

        # Legitimate zero-row LOLA result -> header-only CSV + .empty marker
        zero_res = td / "zero_rows.csv"
        zero_res.write_text("stale,row\n1,2\n", encoding="utf-8")
        p_zero = run([rscript, script, str(query), str(background), str(dbdir),
                      str(zero_res), "LOLACore", "hg38", "Bcell"],
                     env=r_env(lib, {"STUB_LOLA_MODE": "zero_rows"}))
        zero_text = zero_res.read_text(encoding="utf-8") if zero_res.exists() else ""
        check(p_zero.returncode == 0 and zero_res.exists() and zero_res.stat().st_size > 0
              and "oddsRatio" in zero_text and marker(zero_res).exists(),
              "LOLA zero-row result was not published as marked header-only CSV: %s%s" % (
                  p_zero.stdout, p_zero.stderr))

        # Read-only database tree: useCache=FALSE must not attempt a write.
        ro_db = make_lola_db(td / "LOLACore_readonly")
        ro_db.chmod(0o555)
        try:
            ro_res = td / "ro.csv"
            p_ro = run([rscript, script, str(query), str(background), str(ro_db),
                        str(ro_res), "LOLACore", "hg38", "Bcell"], env=r_env(lib))
            check(p_ro.returncode == 0 and ro_res.exists() and ro_res.stat().st_size > 0,
                  "LOLA failed on a read-only database path: %s%s" % (p_ro.stdout, p_ro.stderr))
            check(not (ro_db / "simplecache.rds").exists()
                  and not (ro_db / "sizes.txt").exists(),
                  "LOLA wrote into a read-only database")
        finally:
            ro_db.chmod(0o755)

        # Concurrent instances against one database must not write/race cache.
        par_db = make_lola_db(td / "LOLACore_parallel")
        procs = []
        par_logs = []
        for idx in range(2):
            plog = td / ("par%d.log" % idx)
            par_logs.append(plog)
            par_res = td / ("par%d.csv" % idx)
            procs.append((subprocess.Popen(
                [rscript, script, str(query), str(background), str(par_db),
                 str(par_res), "LOLACore", "hg38", "Bcell"],
                cwd=str(ROOT), env=r_env(lib, {"STUB_LOLA_LOG": str(plog)}),
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True), par_res))
        for proc, par_res in procs:
            out, err = proc.communicate(timeout=120)
            check(proc.returncode == 0 and par_res.exists() and par_res.stat().st_size > 0,
                  "parallel LOLA instance failed: %s%s" % (out, err))
        check(all(plog.exists() and "useCache=FALSE" in plog.read_text(encoding="utf-8")
                  for plog in par_logs),
              "parallel LOLA instance did not pass useCache=FALSE")
        check(not (par_db / "simplecache.rds").exists()
              and not (par_db / "sizes.txt").exists(),
              "parallel LOLA instances wrote cache/sizes into the database")

        # Mutation proof: reverting to direct loadRegionDB writes into the DB.
        mut = td / "mutated_LOLA.R"
        shutil.copy(SCRIPTS / "empty_result.R", td / "empty_result.R")
        src = (SCRIPTS / "region_enrichment_analysis_LOLA.R").read_text(encoding="utf-8")
        check("stage_lola_db" in src, "LOLA script lacks per-process scratch staging")
        mutated = re.sub(
            r"database <- local\(\{.*?\n\}\)",
            "database <- loadRegionDB(file.path(database_path), useCache = FALSE)",
            src, count=1, flags=re.S)
        check(mutated != src, "mutation failed to replace LOLA scratch staging")
        mut.write_text(mutated, encoding="utf-8")
        mut_db = make_lola_db(td / "LOLACore_mut")
        p_mut = run([rscript, str(mut), str(query), str(background), str(mut_db),
                     str(td / "mut.csv"), "LOLACore", "hg38", "Bcell"], env=r_env(lib))
        check(p_mut.returncode == 0 and (mut_db / "sizes.txt").exists(),
              "mutation: old direct LOLA load did not write into the reference DB: %s%s" % (
                  p_mut.stdout, p_mut.stderr))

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
            check(marker(res).exists(),
                  "LOLA %s early exit lacked legitimate-empty marker" % label)

        # missing oddsRatio column must fail closed
        res = td / "no_odds.csv"
        p = run([rscript, script, str(query), str(background), str(td), str(res),
                 "LOLACore", "hg38", "Bcell"],
                env=r_env(lib, {"STUB_LOLA_MODE": "no_odds"}))
        check(p.returncode != 0, "LOLA missing-oddsRatio guard did not exit nonzero")
        check(not res.exists(), "LOLA missing-oddsRatio guard created an output file")
        check("oddsRatio" in (p.stdout + p.stderr),
              "LOLA missing-oddsRatio guard lacks a clear message")



def test_lola_real_cache():
    """Exercise the real LOLA 1.32.0 + simpleCache 0.4.2 code path."""
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; real LOLA cache test skipped")
        return
    probe_env = os.environ.copy()
    extra_libs = probe_env.get("LOLA_R_LIBS", "").strip()
    if extra_libs:
        prev = probe_env.get("R_LIBS", "")
        probe_env["R_LIBS"] = extra_libs + (os.pathsep + prev if prev else "")
    probe = run([rscript, "-e",
                 "cat(requireNamespace('LOLA', quietly=TRUE) && "
                 "as.character(packageVersion('LOLA')) == '1.32.0' && "
                 "requireNamespace('simpleCache', quietly=TRUE) && "
                 "as.character(packageVersion('simpleCache')) == '0.4.2')"],
                env=probe_env)
    if probe.stdout.strip() != "TRUE":
        print("SKIP: real LOLA 1.32.0 + simpleCache 0.4.2 not installed; real cache test skipped")
        return
    import hashlib

    def snapshot(root):
        out = []
        for p in sorted(root.rglob("*")):
            rel = str(p.relative_to(root))
            mode = p.stat().st_mode & 0o777
            if p.is_file():
                out.append((rel, "f", mode, hashlib.sha256(p.read_bytes()).hexdigest()))
            elif p.is_dir():
                out.append((rel, "d", mode, ""))
        return out

    def set_readonly(root):
        for p in sorted(root.rglob("*"), reverse=True):
            p.chmod(0o555 if p.is_dir() else 0o444)
        root.chmod(0o555)

    def set_writable(root):
        root.chmod(0o755)
        for p in sorted(root.rglob("*")):
            p.chmod(0o755 if p.is_dir() else 0o644)

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        db = td / "hg38"
        shutil.copytree(ROOT / "test/resources/LOLACore/hg38", db)
        set_readonly(db)
        before = snapshot(db)
        tmpdir = td / "rtmp"
        tmpdir.mkdir()
        env = probe_env.copy()
        env["TMPDIR"] = str(tmpdir)
        query = ROOT / "test/data/CorcesATAC/Bcell_open_regions.bed"
        background = ROOT / "test/data/CorcesATAC/all_regions.bed"
        script = str(SCRIPTS / "region_enrichment_analysis_LOLA.R")
        args = [rscript, script, str(query), str(background), str(db),
                str(td / "real.csv"), "LOLACore", "hg38", "Bcell"]
        try:
            p = run(args, env=env)
            check(p.returncode == 0,
                  "real LOLA 1.32 failed on read-only DB with scratch staging: %s%s" % (
                      p.stdout, p.stderr))
            out = td / "real.csv"
            check(out.exists() and out.stat().st_size > 0,
                  "real LOLA 1.32 produced no result on read-only DB")
            check(snapshot(db) == before,
                  "real LOLA 1.32 wrote into the read-only reference DB")

            # Two concurrent real LOLA processes on one shared read-only DB.
            procs = []
            for idx in range(2):
                p_out = td / ("real_par%d.csv" % idx)
                procs.append((subprocess.Popen(
                    [rscript, script, str(query), str(background), str(db),
                     str(p_out), "LOLACore", "hg38", "Bcell"],
                    cwd=str(ROOT), env=env, stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE, text=True), p_out))
            for proc, p_out in procs:
                so, se = proc.communicate(timeout=180)
                check(proc.returncode == 0 and p_out.exists() and p_out.stat().st_size > 0,
                      "real LOLA 1.32 parallel instance failed: %s%s" % (so, se))
            check(snapshot(db) == before,
                  "parallel real LOLA 1.32 wrote into the reference DB")
            leftovers = list(tmpdir.rglob("lola-db-scratch-*"))
            check(not leftovers, "real LOLA scratch directories were not cleaned: %r" % leftovers)

            # Mutation proof: old direct loadRegionDB writes sizes/cache into DB.
            mut = td / "mutated_real_LOLA.R"
            shutil.copy(SCRIPTS / "empty_result.R", td / "empty_result.R")
            src = (SCRIPTS / "region_enrichment_analysis_LOLA.R").read_text(encoding="utf-8")
            mutated = re.sub(
                r"database <- local\(\{.*?\n\}\)",
                "database <- loadRegionDB(file.path(database_path), useCache = FALSE)",
                src, count=1, flags=re.S)
            check(mutated != src, "real LOLA mutation failed to bypass scratch staging")
            mut.write_text(mutated, encoding="utf-8")
            mut_db = td / "hg38_mut"
            shutil.copytree(ROOT / "test/resources/LOLACore/hg38", mut_db)
            p_mut = run([rscript, str(mut), str(query), str(background), str(mut_db),
                         str(td / "real_mut.csv"), "LOLACore", "hg38", "Bcell"], env=env)
            wrote = (mut_db / "sizes.txt").exists() or list(mut_db.rglob("*_files.RData")) != []
            check(p_mut.returncode == 0 and wrote,
                  "mutation: old direct LOLA load did not write cache/sizes into DB: %s%s" % (
                      p_mut.stdout, p_mut.stderr))
        finally:
            set_writable(db)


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
        check(not marker(res).exists(), "RcisTarget success left an empty-result marker")

        zero_res = td / "zero.csv"
        zero_res.write_text("stale,row\n1,2\n", encoding="utf-8")
        p_zero = run([rscript, script, str(genes), str(background), str(db), str(motif),
                      str(zero_res)] + tail,
                     env=r_env(lib, {"STUB_RCISTARGET_MODE": "zero_rows"}))
        zero_text = zero_res.read_text(encoding="utf-8") if zero_res.exists() else ""
        check(p_zero.returncode == 0 and zero_res.exists() and zero_res.stat().st_size > 0
              and "motif" in zero_text and marker(zero_res).exists(),
              "RcisTarget zero-row result was not published as marked header-only CSV: %s%s" % (
                  p_zero.stdout, p_zero.stderr))

        # empty query / empty background / zero overlap early exits -> empty output, exit 0
        empty = td / "empty.txt"
        empty.write_text("", encoding="utf-8")
        write_marker(empty, "test marked empty GREAT gene list")
        no_overlap = td / "no_overlap.txt"
        no_overlap.write_text("GENE_NOT_IN_DB\n", encoding="utf-8")
        for label, g, bg in (("empty-genes", empty, background),
                             ("empty-background", genes, empty),
                             ("zero-overlap", no_overlap, background)):
            out = td / (label + ".csv")
            out.write_text("stale,row\n1,2\n", encoding="utf-8")
            p = run([rscript, script, str(g), str(bg), str(db), str(motif), str(out)] + tail,
                    env=r_env(lib))
            check(p.returncode == 0 and out.exists() and out.stat().st_size == 0
                  and marker(out).exists(),
                  "RcisTarget %s path did not leave a marked empty output: %s%s" % (label, p.stdout, p.stderr))

        # Failure injection: bare zero-byte GREAT gene list without marker fails
        bare = td / "bare.txt"
        bare.write_text("", encoding="utf-8")
        out_bare = td / "bare.csv"
        p_bare = run([rscript, script, str(bare), str(background), str(db), str(motif),
                      str(out_bare)] + tail, env=r_env(lib))
        check(p_bare.returncode != 0 and not out_bare.exists() and not marker(out_bare).exists(),
              "RcisTarget accepted bare zero-byte genes without marker: %s%s" % (p_bare.stdout, p_bare.stderr))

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
        # 0-byte HDF5 fail-closed branch is stdlib-only; stale outputs and
        # markers must be cleared before the failure.
        empty = td / "empty.hdf5"
        empty.write_bytes(b"")
        outs = [td / "m.csv", td / "h.csv", td / "c.csv"]
        for o in outs:
            o.write_text("stale,row\n1,2\n", encoding="utf-8")
            write_marker(o, "stale marker")
        p = run([sys.executable, script, str(empty)] + [str(o) for o in outs] +
                ["REGION", "Direct_annot"])
        check(p.returncode != 0, "process_results_pycisTarget empty HDF5 did not fail")
        check(not any(o.exists() for o in outs) and not any(marker(o).exists() for o in outs),
              "process_results_pycisTarget empty HDF5 left stale outputs/markers")

        if importlib.util.find_spec("pandas") is None:
            print("SKIP: pandas unavailable; process_results_pycisTarget success branch skipped")
            return
        stub = td / "pystub"
        (stub / "pycistarget").mkdir(parents=True)
        (stub / "pycistarget" / "__init__.py").write_text("", encoding="utf-8")
        (stub / "pycistarget" / "input_output.py").write_text(
            "import os\n"
            "import pandas as pd\n"
            "class _Group: pass\n"
            "def read_hdf5(path):\n"
            "    g = _Group()\n"
            "    if os.environ.get('STUB_PYCISTARGET_EMPTY') == '1':\n"
            "        g.motif_enrichment = pd.DataFrame(\n"
            "            {'Direct_annot': [], 'AUC': [], 'NES': [], 'nEnrGenes': []},\n"
            "            index=pd.Index([], name='motif'))\n"
            "        g.motif_hits = {'database': [], 'region_set': []}\n"
            "        g.cistromes = {'database': [], 'region_set': []}\n"
            "        return {'REGION': g}\n"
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
        check(not any(marker(o).exists() for o in outs),
              "process_results_pycisTarget nonempty result left empty markers")

        # Legitimate zero-row HDF5 result -> header-only CSVs + .empty markers
        zero_outs = [td / "zm.csv", td / "zh.csv", td / "zc.csv"]
        for o in zero_outs:
            o.write_text("stale,row\n1,2\n", encoding="utf-8")
        env_zero = dict(env)
        env_zero["STUB_PYCISTARGET_EMPTY"] = "1"
        pz = run([sys.executable, script, str(hdf5)] + [str(o) for o in zero_outs] +
                 ["REGION", "Direct_annot"], env=env_zero)
        check(pz.returncode == 0,
              "process_results_pycisTarget zero-row result failed: %s%s" % (pz.stdout, pz.stderr))
        check(all(o.exists() and o.stat().st_size > 0 and marker(o).exists()
                  for o in zero_outs),
              "process_results_pycisTarget zero-row result was not marked header-only CSVs")
        check("stale" not in zero_outs[0].read_text(encoding="utf-8")
              and "Direct_annot" in zero_outs[0].read_text(encoding="utf-8"),
              "process_results_pycisTarget zero-row motif CSV lacks header/stale cleanup")
        # A subsequent nonempty run clears the markers
        pn = run([sys.executable, script, str(hdf5)] + [str(o) for o in zero_outs] +
                 ["REGION", "Direct_annot"], env=env)
        check(pn.returncode == 0 and all(not marker(o).exists() for o in zero_outs),
              "process_results_pycisTarget nonempty rerun left stale zero-row markers")

        # Mutation proof: old direct to_csv writes unmarked header-only CSVs.
        src_ps = (SCRIPTS / "process_results_pycisTarget.py").read_text(encoding="utf-8")
        mut_ps = src_ps.replace(
            "from result_io import clear_output, write_csv_result",
            "from result_io import clear_output")
        mut_ps = re.sub(
            r'write_csv_result\((\w+), (\w+), index=True,\s*\n\s*reason="[^"]*"\)',
            r"\2.to_csv(\1)", mut_ps)
        mut_path = td / "mutated_process.py"
        mut_path.write_text(mut_ps, encoding="utf-8")
        mut_outs = [td / "mm.csv", td / "mh.csv", td / "mc.csv"]
        env_mut = dict(env_zero)
        env_mut["PYTHONPATH"] = str(SCRIPTS) + os.pathsep + env_mut.get("PYTHONPATH", "")
        pm = run([sys.executable, str(mut_path), str(hdf5)] + [str(o) for o in mut_outs] +
                 ["REGION", "Direct_annot"], env=env_mut)
        check(pm.returncode == 0 and all(o.exists() for o in mut_outs)
              and not any(marker(o).exists() for o in mut_outs),
              "mutation: old pycisTarget direct-write did not reproduce unmarked zero-row outputs: %s%s" % (
                  pm.stdout, pm.stderr))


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

        # marked zero-byte and marked header-only branches produce message plots
        for label, content in (("empty", ""),
                               ("header-only-marked", "Term,Overlap,P_value,Adjusted_P_value,Odds_Ratio,Gene_set\n")):
            inp = td / (label + ".csv")
            inp.write_text(content, encoding="utf-8")
            write_marker(inp)
            out = td / "MsgBcell_DB.png"
            if out.exists():
                out.unlink()
            p = run([rscript, script, str(inp), str(out), "ORA_GSEApy", "DB", "MsgBcell",
                     "scripts/utils.R", "25"] + TOOL_COLUMNS["ORA_GSEApy"], env=env)
            check(p.returncode == 0 and out.exists() and out.stat().st_size > 0,
                  "enrichment_plot.R %s branch failed: %s%s" % (label, p.stdout, p.stderr))

        # Unmarked header-only result and bare zero-byte result fail closed
        for label, content in (("bare_empty", ""),
                               ("header-only-unmarked", "Term,Overlap,P_value,Adjusted_P_value,Odds_Ratio,Gene_set\n")):
            inp = td / (label + ".csv")
            inp.write_text(content, encoding="utf-8")
            out_bare = td / (label + ".png")
            p_bare = run([rscript, script, str(inp), str(out_bare), "ORA_GSEApy", "DB", "Bare",
                          "scripts/utils.R", "25"] + TOOL_COLUMNS["ORA_GSEApy"], env=env)
            check(p_bare.returncode != 0 and not out_bare.exists(),
                  "enrichment_plot.R accepted %s without marker" % label)

        # Schema check: nonempty result missing required columns fails closed
        bad_schema = td / "bad_schema.csv"
        bad_schema.write_text("Term,Overlap\nTerm A,10/100\n", encoding="utf-8")
        out_schema = td / "Schema_DB.png"
        p_schema = run([rscript, script, str(bad_schema), str(out_schema), "ORA_GSEApy", "DB", "Schema",
                        "scripts/utils.R", "25"] + TOOL_COLUMNS["ORA_GSEApy"], env=env)
        check(p_schema.returncode != 0 and not out_schema.exists(),
              "enrichment_plot.R accepted a CSV missing required columns")

        # malformed overlap fails closed instead of eval(parse()) coercion
        inp = td / "bad.csv"
        inp.write_text("Term,Overlap,P_value,Adjusted_P_value,Odds_Ratio,Gene_set\n"
                       "Term A,not-a-fraction,0.001,0.01,4.0,DB\n", encoding="utf-8")
        out = td / "BadBcell_DB.png"
        p = run([rscript, script, str(inp), str(out), "ORA_GSEApy", "DB", "BadBcell",
                 "scripts/utils.R", "25"] + TOOL_COLUMNS["ORA_GSEApy"], env=env)
        check(p.returncode != 0, "enrichment_plot.R malformed overlap did not fail closed")
        check(not out.exists(), "enrichment_plot.R malformed overlap created a plot")




GREAT_STUB_R = r'''
read_gmt <- function(...) list(Path = c("GENE1"))
great <- function(...) list(stub = TRUE)
getEnrichmentTable <- function(...) {
  if (identical(Sys.getenv("STUB_GREAT_MODE"), "nonempty")) {
    return(data.frame(
      id = c("T1", "T2", "T3", "T4"),
      description = c("desc1", "desc2", "desc3", "desc4"),
      p_value_hyper = c(1e-4, 2e-4, 0.3, 4e-4),
      p_adjust_hyper = c(0.001, 0.005, 0.2, 0.002),
      fold_enrichment_hyper = c(1.5, 2, 3, 4),
      observed_region_hits = c(3L, 2L, 1L, 4L),
      stringsAsFactors = FALSE))
  }
  data.frame(
    id = character(0), description = character(0),
    p_value_hyper = numeric(0), p_adjust_hyper = numeric(0),
    fold_enrichment_hyper = numeric(0), observed_region_hits = integer(0),
    stringsAsFactors = FALSE)
}
getRegionGeneAssociations <- function(res, term_id) {
  log <- Sys.getenv("STUB_GREAT_LOG")
  if (nzchar(log)) cat(term_id, "\n", file = log, append = TRUE)
  data.frame(
    seqnames = "chr1", start = 101L, end = 200L,
    annotated_genes = I(list(c("G1", "G2"))),
    stringsAsFactors = FALSE)
}
'''
RTracklayer_STUB_R = r'''
import <- function(...) list()
'''
GENOMICRANGES_STUB_R = r'''
seqnames <- function(x) as.character(x$seqnames)
start <- function(x) as.integer(x$start)
end <- function(x) as.integer(x$end)
'''


def test_great_script_branches():
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; GREAT script branch tests skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        lib = td / "lib"
        lib.mkdir()
        install_stub_package(td, lib, "rGREAT",
                             ["read_gmt", "great", "getEnrichmentTable",
                              "getRegionGeneAssociations"], GREAT_STUB_R)
        install_stub_package(td, lib, "GenomicRanges",
                             ["seqnames", "start", "end"], GENOMICRANGES_STUB_R)
        install_stub_package(td, lib, "rtracklayer", ["import"], RTracklayer_STUB_R)
        install_stub_package(td, lib, "data.table", ["fwrite"], DATA_TABLE_STUB_R)
        empty = td / "empty.bed"
        empty.write_text("", encoding="utf-8")
        nonempty = td / "query.bed"
        nonempty.write_text("chr1\t0\t100\n", encoding="utf-8")
        db = td / "db.gmt"
        db.write_text("Path\tna\tGENE1\n", encoding="utf-8")

        great_script = str(SCRIPTS / "region_enrichment_analysis_GREAT.R")
        for label, q, bg in (("empty-query", empty, nonempty),
                             ("empty-background", nonempty, empty)):
            out = td / ("great_" + label + ".csv")
            out.write_text("stale,row\n1,2\n", encoding="utf-8")
            p = run([rscript, great_script, str(q), str(bg), str(db), str(out),
                     "hg38", "1", "0", "basalPlusExt", "5000", "1000", "1000000",
                     "1", "p_adjust_hyper", "0.01"], env=r_env(lib))
            check(p.returncode == 0 and out.exists() and out.stat().st_size == 0
                  and marker(out).exists(),
                  "GREAT %s early exit did not write a marked empty output: %s%s" % (
                      label, p.stdout, p.stderr))

        zero_out = td / "great_zero.csv"
        zero_out.write_text("stale,row\n1,2\n", encoding="utf-8")
        p_zero = run([rscript, great_script, str(nonempty), str(nonempty), str(db),
                      str(zero_out), "hg38", "1", "0", "basalPlusExt", "5000", "1000",
                      "1000000", "1", "p_adjust_hyper", "0.01"], env=r_env(lib))
        zero_text = zero_out.read_text(encoding="utf-8") if zero_out.exists() else ""
        check(p_zero.returncode == 0 and zero_out.exists() and zero_out.stat().st_size > 0
              and "p_adjust_hyper" in zero_text and marker(zero_out).exists(),
              "GREAT zero-row result was not published as marked header-only CSV: %s%s" % (
                  p_zero.stdout, p_zero.stderr))

        # great_map_associated_regions: 0 none, -1 all significant terms,
        # n >= 1 top n significant terms (default 1 = top term only).
        expected_by_map = {
            "0": [],
            "-1": ["T1", "T2", "T4"],
            "1": ["T1"],
            "2": ["T1", "T4"],
        }
        for map_value, expected_terms in expected_by_map.items():
            out = td / ("great_map_%s.csv" % map_value.replace("-", "neg"))
            log = td / ("great_map_%s.log" % map_value.replace("-", "neg"))
            if log.exists():
                log.unlink()
            p_map = run(
                [rscript, great_script, str(nonempty), str(nonempty), str(db),
                 str(out), "hg38", "1", "0", "basalPlusExt", "5000", "1000",
                 "1000000", map_value, "p_adjust_hyper", "0.01"],
                env=r_env(lib, {"STUB_GREAT_MODE": "nonempty",
                                "STUB_GREAT_LOG": str(log)}))
            check(p_map.returncode == 0 and out.exists() and out.stat().st_size > 0,
                  "GREAT map=%s nonempty run failed: %s%s" % (
                      map_value, p_map.stdout, p_map.stderr))
            calls = log.read_text(encoding="utf-8").split() if log.exists() else []
            check(calls == expected_terms,
                  "GREAT map=%s getRegionGeneAssociations calls %r, expected %r" % (
                      map_value, calls, expected_terms))
            if out.exists():
                with open(str(out), newline="") as fh:
                    rows = list(csv.DictReader(fh))
                by_id = {r["id"]: r for r in rows}
                annotated = [tid for tid in ("T1", "T2", "T3", "T4")
                             if by_id.get(tid, {}).get("regions")
                             or by_id.get(tid, {}).get("annotated_genes")]
                check(annotated == expected_terms,
                      "GREAT map=%s annotated rows %r, expected %r" % (
                          map_value, annotated, expected_terms))
                if "T3" in by_id:
                    check(not by_id["T3"]["regions"] and not by_id["T3"]["annotated_genes"],
                          "GREAT map=%s unexpectedly annotated non-significant T3" % map_value)
                for tid in expected_terms:
                    check(by_id[tid]["regions"] == "chr1:100-200"
                          and by_id[tid]["annotated_genes"] == "G1,G2",
                          "GREAT map=%s row %s lacks BED-style regions/genes: %r" % (
                              map_value, tid, by_id[tid]))

        assoc_script = str(SCRIPTS / "region_gene_association_GREAT.R")
        genes = td / "genes.txt"
        table = td / "assoc.csv"
        plot = td / "assoc.pdf"
        for out in (genes, table, plot):
            out.write_text("stale\n", encoding="utf-8")
        p = run([rscript, assoc_script, str(empty), str(db), str(genes), str(table),
                 str(plot), "hg38", "1", "0", "basalPlusExt", "5000", "1000",
                 "1000000"], env=r_env(lib))
        check(p.returncode == 0 and all(out.exists() and out.stat().st_size == 0
                                         and marker(out).exists()
                                         for out in (genes, table, plot)),
              "region_gene_association_GREAT empty input did not write marked empty outputs: %s%s" % (
                  p.stdout, p.stderr))


def test_overview_plot_branches():
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; overview_plot.R branch tests skipped")
        return
    probe = run([rscript, "-e",
                 "cat(all(c('ggplot2','data.table','reshape2','pheatmap') %in% "
                 "rownames(installed.packages())))"])
    if probe.stdout.strip() != "TRUE":
        print("SKIP: R overview_plot dependencies unavailable; overview_plot tests skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        lib = td / "lib"
        lib.mkdir()
        install_stub_package(td, lib, "svglite", [], "")
        env = os.environ.copy()
        prev = env.get("R_LIBS", "")
        env["R_LIBS"] = str(lib) + (os.pathsep + prev if prev else "")
        script = str(SCRIPTS / "overview_plot.R")
        base_args = ["ORA_GSEApy", "DB", "ATAC", "scripts/utils.R",
                     "Term", "Adjusted_P_value", "Odds_Ratio", "5", "4", "5", "0.05", "1"]

        # Marked legitimate empty aggregated input -> message plots, exit 0
        inp = td / "empty.csv"
        inp.write_text("", encoding="utf-8")
        write_marker(inp, "test marked empty aggregate")
        top = td / "top.png"
        spec = td / "spec.png"
        p = run([rscript, script, str(inp), str(top), str(spec)] + base_args, env=env)
        check(p.returncode == 0 and top.exists() and top.stat().st_size > 0
              and spec.exists() and spec.stat().st_size > 0,
              "overview_plot.R marked-empty branch failed: %s%s" % (p.stdout, p.stderr))

        # Marked header-only aggregate is legitimate empty -> message plots
        hdr = td / "header.csv"
        hdr.write_text("name,Term,P_value,Adjusted_P_value,Odds_Ratio\n", encoding="utf-8")
        write_marker(hdr, "test marked header-only aggregate")
        top_h = td / "ht.png"
        spec_h = td / "hs.png"
        p_hdr = run([rscript, script, str(hdr), str(top_h), str(spec_h)] + base_args, env=env)
        check(p_hdr.returncode == 0 and top_h.exists() and spec_h.exists(),
              "overview_plot.R marked header-only branch failed: %s%s" % (p_hdr.stdout, p_hdr.stderr))

        # Bare zero-byte and unmarked header-only aggregates fail closed
        for label, content in (("bare", ""),
                               ("header-unmarked", "name,Term,P_value,Adjusted_P_value,Odds_Ratio\n")):
            bad = td / (label + ".csv")
            bad.write_text(content, encoding="utf-8")
            p_bad = run([rscript, script, str(bad), str(td / (label + "t.png")),
                         str(td / (label + "s.png"))] + base_args, env=env)
            check(p_bad.returncode != 0 and not (td / (label + "t.png")).exists(),
                  "overview_plot.R accepted %s aggregate without marker" % label)

        # Nonempty but missing required schema columns must fail closed
        schema = td / "schema.csv"
        schema.write_text("name,Term\nA,T1\n", encoding="utf-8")
        p_schema = run([rscript, script, str(schema), str(td / "st.png"), str(td / "ss.png")] + base_args, env=env)
        check(p_schema.returncode != 0 and not (td / "st.png").exists(),
              "overview_plot.R accepted aggregate CSV missing required columns")


OVERVIEW_CAPTURE_OVERRIDE = r'''
# Test override: capture plot data/factor order instead of rendering PNGs.
ggsave_new <- function(filename, results_path, plot, width=5, height=5, units="in"){
  cap <- Sys.getenv("STUB_OVERVIEW_CAPTURE")
  if (!nzchar(cap)) stop("STUB_OVERVIEW_CAPTURE not set")
  df <- as.data.frame(plot$data)
  df$term_levels <- paste(levels(plot$data$terms), collapse="||")
  df$feature_levels <- paste(levels(plot$data$feature_set), collapse="||")
  fs <- plot$scales$get_scales("fill")
  ss <- plot$scales$get_scales("size")
  df$fill_label <- if (!is.null(fs)) fs$name else ""
  df$size_label <- if (!is.null(ss)) ss$name else ""
  utils::write.csv(df, paste0(cap, ".", filename, ".data.csv"), row.names=FALSE)
  stars <- NULL
  for (layer in plot$layers) {
    if (is.data.frame(layer$data) && nrow(layer$data) > 0) {
      stars <- as.data.frame(layer$data)
      break
    }
  }
  if (!is.null(stars)) {
    utils::write.csv(stars, paste0(cap, ".", filename, ".stars.csv"), row.names=FALSE)
  }
  invisible(file.create(paste0(results_path, "/", filename, ".captured")))
}
'''


def read_csv_rows(path):
    with open(str(path), newline="") as fh:
        return list(csv.DictReader(fh))


def test_overview_plot_semantics():
    rscript, _ = r_toolchain()
    if not rscript:
        print("SKIP: R/Rscript unavailable; overview_plot semantics tests skipped")
        return
    probe = run([rscript, "-e",
                 "cat(all(c('ggplot2','data.table','reshape2','pheatmap') %in% "
                 "rownames(installed.packages())))"])
    if probe.stdout.strip() != "TRUE":
        print("SKIP: R overview_plot dependencies unavailable; semantics tests skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        lib = td / "lib"
        lib.mkdir()
        install_stub_package(td, lib, "svglite", [], "")
        custom = td / "scripts"
        custom.mkdir()
        shutil.copy2(str(SCRIPTS / "utils.R"), str(custom / "utils.R"))
        shutil.copy2(str(SCRIPTS / "empty_result.R"), str(custom / "empty_result.R"))
        with open(str(custom / "utils.R"), "a", encoding="utf-8") as fh:
            fh.write(OVERVIEW_CAPTURE_OVERRIDE)
        env = os.environ.copy()
        prev = env.get("R_LIBS", "")
        env["R_LIBS"] = str(lib) + (os.pathsep + prev if prev else "")
        script = str(SCRIPTS / "overview_plot.R")

        # GREAT: log2 + or_cap apply to fold_enrichment_hyper; rows always
        # clustered; cluster_summary=0 keeps columns in input order; adjp_th
        # selects significant terms for specificTerms/stars without dropping
        # non-significant terms from topTerms or the input CSV.
        great_csv = td / "great.csv"
        great_csv.write_text(
            "name,description,p_adjust_hyper,fold_enrichment_hyper\n"
            "S1,T1,0.001,16\nS2,T1,0.001,16\n"
            "S1,T2,0.002,2\nS2,T2,0.002,2\n"
            "S1,T3,0.003,1024\nS2,T3,0.003,1024\n"
            "S1,T4,0.2,1.4142135623730951\nS2,T4,0.2,1.4142135623730951\n",
            encoding="utf-8")
        cap = td / "cap_great"
        e = env.copy()
        e["STUB_OVERVIEW_CAPTURE"] = str(cap)
        p = run([rscript, script, str(great_csv), str(td / "gt.png"), str(td / "gs.png"),
                 "GREAT", "DB", "ATAC", str(custom / "utils.R"),
                 "description", "p_adjust_hyper", "fold_enrichment_hyper",
                 "4", "4", "5", "0.01", "0"], env=e)
        check(p.returncode == 0, "overview_plot GREAT semantics run failed: %s%s"
              % (p.stdout, p.stderr))
        top_path = Path(str(cap) + ".ATAC_DB_summary_topTerms.data.csv")
        spec_path = Path(str(cap) + ".ATAC_DB_summary_specificTerms.data.csv")
        top_stars_path = Path(str(cap) + ".ATAC_DB_summary_topTerms.stars.csv")
        spec_stars_path = Path(str(cap) + ".ATAC_DB_summary_specificTerms.stars.csv")
        if not all(x.exists() for x in (top_path, spec_path, top_stars_path, spec_stars_path)):
            check(False, "overview_plot GREAT semantics capture files missing")
        else:
            top = read_csv_rows(top_path)
            spec = read_csv_rows(spec_path)
            top_stars = read_csv_rows(top_stars_path)
            spec_stars = read_csv_rows(spec_stars_path)
            check(len(top) == 8, "GREAT topTerms expected 4 terms x 2 features, got %d rows" % len(top))
            check(set(r["terms"] for r in top) == {"T1", "T2", "T3", "T4"},
                  "GREAT topTerms should keep all selected terms including non-significant T4")
            check(all(r["feature_levels"] == "S1||S2" for r in top),
                  "cluster_summary=0 must keep summary-plot columns in input order")
            check(all(r["term_levels"] != "T1||T2||T3||T4" for r in top)
                  and top[0]["term_levels"] == "T2||T4||T1||T3",
                  "summary-plot term rows must always be hierarchically clustered/reordered")
            check(all(r["fill_label"] == "log2(fold_enrichment_hyper)" for r in top),
                  "GREAT summary plot must use log2(fold_enrichment_hyper) fill label")
            check(all("-log10(" in r["size_label"] and "p_adjust_hyper" in r["size_label"]
                      for r in top),
                  "GREAT summary plot size label should be -log10(p_adjust_hyper)")
            by_effect = {}
            for r in top:
                by_effect[(r["terms"], r["feature_set"])] = float(r["effect"])
            check(abs(by_effect[("T3", "S1")] - 5.0) < 1e-6
                  and abs(by_effect[("T3", "S2")] - 5.0) < 1e-6,
                  "or_cap must cap GREAT log2(fold enrichment) at 5: %r" % by_effect)
            check(abs(by_effect[("T1", "S1")] - 4.0) < 1e-6,
                  "GREAT log2(16) effect should be 4, got %r" % by_effect[("T1", "S1")])
            check(abs(by_effect[("T2", "S1")] - 1.0) < 1e-6,
                  "GREAT log2(2) effect should be 1, got %r" % by_effect[("T2", "S1")])
            check(set(r["terms"] for r in spec) == {"T1", "T2", "T3"},
                  "specificTerms must exclude non-significant T4 (p_adjust 0.2 > 0.01)")
            check(set(r["terms"] for r in top_stars) == {"T1", "T2", "T3"},
                  "topTerms stars must exclude non-significant T4")
            check(set(r["terms"] for r in spec_stars) == {"T1", "T2", "T3"},
                  "specificTerms stars must exclude non-significant T4")

        # preranked_GSEApy: cluster_summary=0 keeps feature-set columns in
        # input order; cluster_summary=1 clusters/reorders them.
        prerank_csv = td / "prerank.csv"
        prerank_csv.write_text(
            "name,Term,NOM_p_val,FDR_q_val,NES,Tag\n"
            "A,T1,0.001,0.001,0,0/1\nB,T1,0.001,0.001,2.5,0/1\nC,T1,0.001,0.001,5,0/1\n"
            "A,T2,0.001,0.001,5,0/1\nB,T2,0.001,0.001,2.5,0/1\nC,T2,0.001,0.001,0,0/1\n",
            encoding="utf-8")
        for flag, expected_levels in ((0, "A||B||C"), (1, "C||A||B")):
            cap_p = td / ("cap_prerank_%d" % flag)
            ep = env.copy()
            ep["STUB_OVERVIEW_CAPTURE"] = str(cap_p)
            pp = run([rscript, script, str(prerank_csv), str(td / ("pt%d.png" % flag)),
                      str(td / ("ps%d.png" % flag)),
                      "preranked_GSEApy", "DB", "RNA", str(custom / "utils.R"),
                      "Term", "FDR_q_val", "NES", "2", "4", "5", "0.05", str(flag)], env=ep)
            check(pp.returncode == 0, "overview_plot preranked cluster_summary=%d failed: %s%s"
                  % (flag, pp.stdout, pp.stderr))
            ptop = Path(str(cap_p) + ".RNA_DB_summary_topTerms.data.csv")
            prows = read_csv_rows(ptop) if ptop.exists() else []
            check(bool(prows) and prows[0]["feature_levels"] == expected_levels,
                  "cluster_summary=%d expected feature-set order %s, got %r" % (
                      flag, expected_levels,
                      prows[0]["feature_levels"] if prows else None))


TOOL_COLUMNS = {
    "ORA_GSEApy": ["P_value", "Adjusted_P_value", "Odds_Ratio", "Overlap", "Term"],
    "preranked_GSEApy": ["NOM_p_val", "FDR_q_val", "NES", "Tag", "Term"],
    "pycisTarget": ["AUC", "NES", "NES", "Motif_hits", "description"],
}


def main():
    for t in (test_lola_script_branches,
              test_lola_real_cache,
              test_rcistarget_script_branches,
              test_great_script_branches,
              test_process_results_pycisTarget_branches,
              test_enrichment_plot_script_branches,
              test_overview_plot_branches,
              test_overview_plot_semantics):
        t()
    if ERRORS:
        print("branch checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("branch checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
