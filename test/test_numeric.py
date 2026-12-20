#!/usr/bin/env python3
"""Offline numeric/regression tests for the enrichment audit fixes.

Stdlib-only where possible; script-level pandas tests skip when pandas is
not installed, and base-R tests skip when Rscript is unavailable.
"""
import argparse
import importlib.util
import math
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


def _load_result_io():
    spec = importlib.util.spec_from_file_location("result_io", str(SCRIPTS / "result_io.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


RIO = _load_result_io()


def marker(path):
    return Path(str(path) + ".empty")


def legit_empty(path):
    RIO.write_empty_output(str(path), "test legitimate empty")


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


def _log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact_or_mle(support, b, c, d):
    """Conditional MLE OR for LOLA's matrix(c(support, b, c, d), 2, 2)."""
    # R fills matrix column-major: [[support, c], [b, d]].
    m = support + b      # column 1 sum
    n = c + d            # column 2 sum
    k = support + c      # row 1 sum
    x = support
    lo = max(0, k - n)
    hi = min(k, m)
    if x <= lo:
        return 0.0
    if x >= hi:
        return float("inf")

    def mean(psi):
        logw = [_log_comb(m, xx) + _log_comb(n, k - xx) + xx * math.log(psi)
                for xx in range(lo, hi + 1)]
        mx = max(logw)
        ws = [math.exp(v - mx) for v in logw]
        total = sum(ws)
        return sum(xx * w for xx, w in zip(range(lo, hi + 1), ws)) / total

    low, high = 1e-12, 1.0
    while mean(high) < x:
        high *= 2.0
    for _ in range(200):
        mid = math.sqrt(low * high)
        if mean(mid) < x:
            low = mid
        else:
            high = mid
    return (low + high) / 2.0


def test_lola_odds_ratio():
    est = fisher_exact_or_mle(15, 5, 20, 60)
    check(abs(est - 8.76375) < 1e-3,
          "synthetic LOLA Fisher OR fixture drift: %r" % est)
    check(abs(15 * 60 / (5 * 20) - 9.0) < 1e-12,
          "cross-product OR fixture drift")
    check(abs(5 / 20 - 0.25) < 1e-12, "b/c fixture drift")
    check(abs(est - 0.25) > 1,
          "Fisher OR fixture must differ clearly from the b/c overwrite")
    src = (SCRIPTS / "region_enrichment_analysis_LOLA.R").read_text(encoding="utf-8")
    check("runLOLA(" in src, "LOLA script missing runLOLA(")
    check("useCache = FALSE" in src and "stage_lola_db" in src,
          "LOLA script must stage a scratch DB and pass useCache = FALSE")
    check(not re.search(r"res\$oddsRatio\s*<-", src),
          "LOLA script still reassigns res$oddsRatio")
    check(not re.search(r"res\$b\s*/\s*res\$c", src),
          "LOLA script still computes b/c")


STUB_GSEAPY = r'''
import csv
import os

class _Parser:
    def read_gmt(self, path):
        db = {}
        with open(path, "r") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) >= 3 and parts[2:]:
                    db[parts[0]] = [g for g in parts[2:] if g]
        return db
    def enrich(self, *args, **kwargs):
        raise NotImplementedError

class _Columns:
    def __init__(self, cols):
        self.values = list(cols)

class _Frame:
    def __init__(self, rows, columns):
        self._rows = [dict(r) for r in rows]
        self._columns = _Columns(columns)
        self.shape = (len(self._rows), len(columns))

    @property
    def columns(self):
        return self._columns

    @columns.setter
    def columns(self, cols):
        old = self._columns.values
        new = list(cols)
        self._rows = [{n: r.get(o) for o, n in zip(old, new)} for r in self._rows]
        self._columns = _Columns(new)

    def __setitem__(self, key, value):
        self._columns.values.append(key)
        for row in self._rows:
            row[key] = value

    def to_csv(self, path, index=False):
        with open(path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=self._columns.values)
            writer.writeheader()
            writer.writerows(self._rows)

class _Result:
    def __init__(self, res2d):
        self.res2d = res2d

def enrich(**kwargs):
    if os.environ.get("STUB_GSEAPY_MODE") == "raise":
        raise ValueError("no hits")
    cols = ["Term", "Overlap", "P-value", "Adjusted P-value",
            "Odds Ratio", "Combined Score", "Genes"]
    if os.environ.get("STUB_GSEAPY_MODE") == "empty":
        return _Result(_Frame([], cols))
    row = {
        "Term": "Pathway A", "Overlap": "2/10", "P-value": 0.01,
        "Adjusted P-value": 0.02, "Odds Ratio": 3.5,
        "Combined Score": 5.0, "Genes": "GENE1;GENE2",
    }
    return _Result(_Frame([row], cols))

def prerank(**kwargs):
    cols = ["Term", "NES", "NOM p-val", "FDR q-val", "Tag %", "Gene %", "Lead_genes"]
    if os.environ.get("STUB_GSEAPY_MODE") == "empty":
        return _Result(_Frame([], cols))
    row = {
        "Term": "Pathway A", "NES": 1.8, "NOM p-val": 0.01,
        "FDR q-val": 0.02, "Tag %": "3/20", "Gene %": "10.00%",
        "Lead_genes": "GENE1;GENE2;GENE3",
    }
    return _Result(_Frame([row], cols))

parser = _Parser()
'''


def make_stub(tmp):
    stub = Path(tmp) / "stub"
    stub.mkdir()
    (stub / "gseapy.py").write_text(STUB_GSEAPY, encoding="utf-8")
    return stub


def run_script(args, stub_dir=None, mode="nonempty"):
    env = os.environ.copy()
    if stub_dir is not None:
        env["PYTHONPATH"] = str(stub_dir) + os.pathsep + env.get("PYTHONPATH", "")
        env["STUB_GSEAPY_MODE"] = mode
    return run([sys.executable] + args, env=env)


def test_result_io_two_run():
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "out.csv"
        out.write_text("stale,row\n1,2\n", encoding="utf-8")
        RIO.write_empty_output(str(out), "unit-test")
        check(out.stat().st_size == 0, "write_empty_output did not clear stale rows")
        check(RIO.has_empty_marker(str(out)) and marker(out).exists(),
              "write_empty_output did not write the legitimacy marker")
        RIO.atomic_write_text(str(out), lambda p: Path(p).write_text("a,b\n1,2\n", encoding="utf-8"))
        check("1,2" in out.read_text(encoding="utf-8"), "atomic_write_text lost content")
        check(not RIO.has_empty_marker(str(out)),
              "atomic_write_text left a stale empty-result marker")
        RIO.write_empty_output(str(out), "unit-test-2")
        check(out.stat().st_size == 0, "second empty write did not truncate")
        check(RIO.has_empty_marker(str(out)), "second empty write lost the marker")

        bare = Path(td) / "bare.csv"
        bare.write_text("", encoding="utf-8")
        failed = False
        try:
            RIO.validate_result_input(str(bare), "bare input")
        except ValueError:
            failed = True
        check(failed, "bare zero-byte input without marker was accepted")
        check(RIO.validate_result_input(str(out), "marked input") is False,
              "marked empty input was not recognized as legitimate empty")
        data = Path(td) / "data.csv"
        data.write_text("a,b\n1,2\n", encoding="utf-8")
        check(RIO.validate_result_input(str(data), "data input") is True,
              "nonempty data input validation failed")
        RIO.clear_output(str(out))
        check(not out.exists() and not marker(out).exists(),
              "clear_output did not remove output/marker")

def test_ora_two_run():
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        stub = make_stub(td)
        q = td / "genes.txt"
        bg = td / "bg.txt"
        gmt = td / "db.gmt"
        out = td / "ORA" / "Azimuth_2023" / "out.csv"
        q.write_text("GENE1\nGENE2\n", encoding="utf-8")
        bg.write_text("GENE1\nGENE2\nGENE3\n", encoding="utf-8")
        gmt.write_text("Pathway A\tna\tGENE1\tGENE2\n", encoding="utf-8")
        script = str(SCRIPTS / "gene_ORA_GSEApy.py")
        args = [script, str(q), str(bg), str(gmt), str(out), "Azimuth_2023"]
        p1 = run_script(args, stub, "nonempty")
        check(p1.returncode == 0, "ORA nonempty run failed: %s%s" % (p1.stdout, p1.stderr))
        text1 = out.read_text(encoding="utf-8") if out.exists() else ""
        check("Pathway A" in text1 and "2/10" in text1, "ORA parsed result content missing")
        check("P_value" in text1 and "Adjusted_P_value" in text1 and "Gene_set" in text1,
              "ORA column renaming/annotation missing")
        p2 = run_script(args, stub, "empty")
        check(p2.returncode == 0, "ORA empty run failed: %s%s" % (p2.stdout, p2.stderr))
        check(out.exists() and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
              "ORA nonempty->empty rerun left stale rows or lacked empty marker")
        out.write_text("stale,row\n1,2\n", encoding="utf-8")
        q.write_text("", encoding="utf-8")
        p3_bare = run_script(args, stub, "nonempty")
        check(p3_bare.returncode != 0 and not out.exists(),
              "ORA bare zero-byte query was not rejected as truncated input")
        legit_empty(q)
        p3 = run_script(args, stub, "nonempty")
        check(p3.returncode == 0 and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
              "ORA legitimately-empty query early exit left stale rows/marker missing")
        out.write_text("stale,row\n1,2\n", encoding="utf-8")
        q.unlink()
        p4 = run_script(args, stub, "nonempty")
        check(p4.returncode == 0 and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
              "ORA missing-query early exit left stale rows/marker missing")
        if importlib.util.find_spec("pandas") is not None:
            RIO.clear_output(str(q))
            q.write_text("GENE1\nGENE2\n", encoding="utf-8")
            out.write_text("stale,row\n1,2\n", encoding="utf-8")
            p5 = run_script(args, stub, "raise")
            check(p5.returncode == 0 and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
                  "ORA ValueError empty-result branch left stale rows/marker missing: %s%s" % (p5.stdout, p5.stderr))
        else:
            print("SKIP: pandas unavailable; ORA ValueError empty-result branch skipped")


def test_preranked_two_run():
    if importlib.util.find_spec("pandas") is None:
        print("SKIP: pandas unavailable; preranked script-level two-run test skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        stub = make_stub(td)
        q = td / "ranked.csv"
        gmt = td / "db.gmt"
        out = td / "preranked" / "Azimuth_2023" / "out.csv"
        q.write_text("gene,score\nGENE1,1.5\nGENE2,0.5\nGENE3,-0.2\n", encoding="utf-8")
        gmt.write_text("Pathway A\tna\tGENE1\tGENE2\tGENE3\n", encoding="utf-8")
        script = str(SCRIPTS / "gene_preranked_GSEApy.py")
        args = [script, str(q), str(gmt), str(out), "Azimuth_2023"]
        p1 = run_script(args, stub, "nonempty")
        check(p1.returncode == 0, "preranked nonempty run failed: %s%s" % (p1.stdout, p1.stderr))
        text1 = out.read_text(encoding="utf-8") if out.exists() else ""
        check("Pathway A" in text1 and "3/20" in text1, "preranked parsed result content missing")
        check("NOM_p_val" in text1 and "FDR_q_val" in text1 and "Tag" in text1,
              "preranked column renaming missing")
        p2 = run_script(args, stub, "empty")
        check(p2.returncode == 0, "preranked empty run failed: %s%s" % (p2.stdout, p2.stderr))
        check(out.exists() and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
              "preranked nonempty->empty rerun left stale rows or lacked empty marker")
        p3 = run_script(args, stub, "nonempty")
        check(p3.returncode == 0 and "Pathway A" in out.read_text(encoding="utf-8")
              and not RIO.has_empty_marker(str(out)),
              "preranked empty->nonempty rerun did not clear empty marker")


def test_aggregate_two_run():
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        a = td / "A_DB.csv"
        b = td / "B_DB.csv"
        out = td / "agg" / "out.csv"
        script = str(SCRIPTS / "aggregate.py")
        args = [script, str(a), str(b), "--out", str(out),
                "--group", "ATAC", "--tool", "GREAT", "--db", "DB"]
        legit_empty(a)
        legit_empty(b)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale,row\n1,2\n", encoding="utf-8")
        p0 = run_script(args)
        check(p0.returncode == 0, "aggregate empty-input run failed: %s%s" % (p0.stdout, p0.stderr))
        check(out.exists() and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
              "aggregate empty-input run left stale rows or lacked empty marker")
        # failure injection: bare zero-byte input must fail closed, not append
        a.write_text("", encoding="utf-8")
        marker(a).unlink()
        out.write_text("stale,row\n1,2\n", encoding="utf-8")
        p_bare = run_script(args)
        check(p_bare.returncode != 0 and not out.exists(),
              "aggregate accepted bare zero-byte input as legitimate empty")

        # pycisTarget side outputs are also cleared on zero results
        legit_empty(a)
        legit_empty(b)
        out2 = td / "agg2" / "ATAC_DB_all.csv"
        out2.parent.mkdir(parents=True, exist_ok=True)
        side = [td / "agg2" / "ATAC_DB_all.motif_hits.csv",
                td / "agg2" / "ATAC_DB_all.cistromes.csv"]
        out2.write_text("stale\n", encoding="utf-8")
        for s in side:
            s.write_text("stale\n", encoding="utf-8")
        p_side = run_script([script, str(a), "--out", str(out2),
                             "--group", "ATAC", "--tool", "pycisTarget", "--db", "DB"])
        check(p_side.returncode == 0, "aggregate pycisTarget run failed: %s%s" % (p_side.stdout, p_side.stderr))
        check(all(p.exists() and p.stat().st_size == 0 and RIO.has_empty_marker(str(p))
                  for p in [out2] + side),
              "aggregate pycisTarget zero-result left stale side outputs/markers")

        if importlib.util.find_spec("pandas") is None:
            print("SKIP: pandas unavailable; aggregate nonempty->empty test skipped")
            return
        RIO.clear_output(str(a))
        RIO.clear_output(str(b))
        a.write_text(",Term,P_value\n0,T1,0.01\n", encoding="utf-8")
        b.write_text(",Term,P_value\n0,T2,0.02\n", encoding="utf-8")
        p1 = run_script(args)
        check(p1.returncode == 0, "aggregate nonempty run failed: %s%s" % (p1.stdout, p1.stderr))
        text1 = out.read_text(encoding="utf-8") if out.exists() else ""
        check("T1" in text1 and "T2" in text1, "aggregate nonempty output missing rows")
        check(not RIO.has_empty_marker(str(out)),
              "aggregate nonempty output retained stale empty marker")
        legit_empty(a)
        legit_empty(b)
        p2 = run_script(args)
        check(p2.returncode == 0, "aggregate second run failed: %s%s" % (p2.stdout, p2.stderr))
        check(out.exists() and out.stat().st_size == 0 and RIO.has_empty_marker(str(out)),
              "aggregate nonempty->empty rerun left stale rows or lacked marker")
        # header-only nonempty input is a truncated/invalid result, not empty
        a.write_text(",Term,P_value\n", encoding="utf-8")
        marker(a).unlink()
        p_hdr = run_script(args)
        check(p_hdr.returncode != 0 and not out.exists(),
              "aggregate accepted a header-only input as a valid result")
        # The same header-only input WITH the producer marker is legitimate empty
        RIO.write_empty_marker(str(a), "test marked header-only input")
        p_hdr_marked = run_script(args)
        check(p_hdr_marked.returncode == 0 and out.exists() and out.stat().st_size == 0
              and RIO.has_empty_marker(str(out)),
              "aggregate rejected marked header-only input or failed to mark empty output")

        # pycisTarget nonempty branch aggregates motif_hits/cistromes too
        pc = td / "pc"
        pc.mkdir()
        r1 = pc / "Bcell_testdb.csv"
        r2 = pc / "Ery_testdb.csv"
        r1.write_text(",Term,P_value\n0,T1,0.01\n", encoding="utf-8")
        r2.write_text(",Term,P_value\n0,T2,0.02\n", encoding="utf-8")
        (pc / "Bcell_testdb.motif_hits.csv").write_text(",Motif\n0,motif_a\n", encoding="utf-8")
        (pc / "Ery_testdb.motif_hits.csv").write_text(",Motif\n0,motif_b\n", encoding="utf-8")
        (pc / "Bcell_testdb.cistromes.csv").write_text(",TF\n0,TF1\n", encoding="utf-8")
        (pc / "Ery_testdb.cistromes.csv").write_text(",TF\n0,TF2\n", encoding="utf-8")
        outpc = td / "aggpc" / "ATAC_testdb_all.csv"
        p_pc = run_script([script, str(r1), str(r2), "--out", str(outpc),
                           "--group", "ATAC", "--tool", "pycisTarget", "--db", "testdb"])
        check(p_pc.returncode == 0,
              "aggregate pycisTarget nonempty branch failed: %s%s" % (p_pc.stdout, p_pc.stderr))
        checks = [
            (outpc, ["T1", "T2", "Bcell", "Ery"]),
            (td / "aggpc" / "ATAC_testdb_all.motif_hits.csv", ["motif_a", "motif_b"]),
            (td / "aggpc" / "ATAC_testdb_all.cistromes.csv", ["TF1", "TF2"]),
        ]
        for path, needles in checks:
            text_pc = path.read_text(encoding="utf-8") if path.exists() else ""
            check(all(n in text_pc for n in needles),
                  "aggregate pycisTarget output %s missing expected rows" % path.name)


def test_prepare_databases_fail_closed():
    script = str(SCRIPTS / "prepare_databases_GSEApy.py")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        gmt_in = td / "in.gmt"
        gmt_out = td / "out.gmt"
        gmt_in.write_text("S\tna\tA\tB\n", encoding="utf-8")
        p = run([sys.executable, script, str(gmt_in), str(gmt_out), "S"])
        check(p.returncode == 0 and gmt_out.read_text(encoding="utf-8") == "S\tna\tA\tB\n",
              "prepare_databases GMT copy failed")

        js_in = td / "in.json"
        js_out = td / "out_json.gmt"
        js_in.write_text('{"Path A": ["G1", "G2"]}', encoding="utf-8")
        p = run([sys.executable, script, str(js_in), str(js_out), "PathA"])
        check(p.returncode == 0 and js_out.read_text(encoding="utf-8") == "Path A\t\tG1\tG2\n",
              "prepare_databases JSON conversion failed")

        bad_in = td / "in.txt"
        bad_out = td / "bad.gmt"
        bad_in.write_text("not a database\n", encoding="utf-8")
        p = run([sys.executable, script, str(bad_in), str(bad_out), "bad"])
        check(p.returncode != 0,
              "prepare_databases unsupported extension returned success")
        check(not bad_out.exists(),
              "prepare_databases unsupported extension created an output file")
        check("Error" in (p.stdout + p.stderr),
              "prepare_databases unsupported extension lacks an error message")


def load_check_static():
    spec = importlib.util.spec_from_file_location("check_static", str(ROOT / "test" / "check_static.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod



def test_export_effective_config_fallback():
    script = str(SCRIPTS / "export_effective_config.py")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        out = td / "fallback.yaml"
        missing = td / "no_such_checkpoint.json"
        p = run([sys.executable, script, "--checkpoint", str(missing),
                 "--template", str(ROOT / "config" / "config.yaml"),
                 "--output", str(out)])
        check(p.returncode == 0, "export_effective_config fallback failed: %s%s" % (p.stdout, p.stderr))
        text = out.read_text(encoding="utf-8") if out.exists() else ""
        check("CHECKED-IN TEMPLATE FALLBACK" in text,
              "fallback export is not explicitly labelled as checked-in template")
        check('project_name: "Corces_CellTypes"' in text,
              "fallback export missing default template value")
        check(not marker(out).exists(), "config_export wrote an empty marker on success")
        # Malformed checkpoint also falls back with an explicit label.
        bad = td / "bad_checkpoint.json"
        bad.write_text("not-json", encoding="utf-8")
        out2 = td / "fallback2.yaml"
        p2 = run([sys.executable, script, "--checkpoint", str(bad),
                  "--template", str(ROOT / "config" / "config.yaml"),
                  "--output", str(out2)])
        text2 = out2.read_text(encoding="utf-8") if out2.exists() else ""
        check(p2.returncode == 0 and "CHECKED-IN TEMPLATE FALLBACK" in text2,
              "malformed checkpoint did not produce a labelled template fallback")


def test_pycistarget_annotations_cli():
    cs = load_check_static()
    cfg = cs.parse_oxoflow_config(ROOT / "main.oxoflow")
    annot = cfg.get("pycistarget_annotations_to_use")
    check(isinstance(annot, str) and bool(annot.strip()),
          "pycistarget_annotations_to_use must be a space-separated string")
    if not isinstance(annot, str):
        return
    expected = annot.split()
    check(all(not any(ch in tok for ch in "[]'\",") for tok in expected),
          "annotation tokens contain list punctuation: %r" % expected)
    check(expected and expected[0] == cfg.get("pycistarget_term_col"),
          "pycistarget_term_col must match first annotations_to_use token")

    motif = (ROOT / "modules" / "motif_enrichment.oxoflow").read_text(encoding="utf-8")
    m = re.search(r'shell = """(.*?)"""', motif, re.S)
    check(m is not None, "pycisTarget shell template missing")
    if m is None:
        return
    shell = m.group(1)
    for key, value in cfg.items():
        if isinstance(value, (str, int, float)):
            shell = shell.replace("{config.%s}" % key, str(value))
    shell = re.sub(r"\{input\[\d+\]\}", "DUMMY_IN", shell)
    shell = re.sub(r"\{output\[\d+\]\}", "DUMMY_OUT", shell)
    shell = shell.replace("{region_set}", "REGION").replace("\\\n", " ")
    tokens = shlex.split(shell)
    check("--annotations_to_use" in tokens,
          "rendered pycisTarget command missing --annotations_to_use")
    if "--annotations_to_use" not in tokens:
        return
    idx = tokens.index("--annotations_to_use")
    values = []
    for tok in tokens[idx + 1:]:
        if tok.startswith("--"):
            break
        values.append(tok)
    check(values == expected,
          "rendered --annotations_to_use tokens %r != configured %r" % (values, expected))
    parser = argparse.ArgumentParser()
    parser.add_argument("--annotations_to_use", nargs="*", action="store", type=str, default=[])
    ns = parser.parse_known_args(["--annotations_to_use"] + values)[0]
    check(ns.annotations_to_use == expected,
          "argparse nargs='*' parsed %r != %r" % (ns.annotations_to_use, expected))

    check(isinstance(cfg.get("pycistarget_db_label"), str) and cfg.get("pycistarget_db_label"),
          "pycistarget_db_label missing")
    for rel in ("modules/motif_enrichment.oxoflow", "modules/plots.oxoflow",
                "modules/aggregate.oxoflow", "modules/visualize.oxoflow"):
        src = (ROOT / rel).read_text(encoding="utf-8")
        check("{config.pycistarget_db_label}" in src,
              "pycisTarget output label not parameterized in %s" % rel)
        check("/pycisTarget/hg38_screen_v10clust/" not in src,
              "hardcoded pycisTarget output directory remains in %s" % rel)


def test_r_regressions():
    rscript = shutil.which("Rscript")
    if not rscript:
        print("SKIP: Rscript unavailable; R regression tests skipped")
        return
    for name in ("test_lola_or.R", "test_plot_overlap.R"):
        p = run([rscript, str(ROOT / "test" / name)])
        check(p.returncode == 0,
              "R regression test %s failed: %s%s" % (name, p.stdout, p.stderr))


def main():
    tests = [
        test_lola_odds_ratio,
        test_result_io_two_run,
        test_ora_two_run,
        test_preranked_two_run,
        test_aggregate_two_run,
        test_prepare_databases_fail_closed,
        test_export_effective_config_fallback,
        test_pycistarget_annotations_cli,
        test_r_regressions,
    ]
    for t in tests:
        t()
    if ERRORS:
        print("numeric checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("numeric checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
