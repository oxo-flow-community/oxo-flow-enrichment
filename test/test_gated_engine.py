#!/usr/bin/env python3
"""Executed engine-plan tests for the default-off pycisTarget/RcisTarget
branches, plus stub-tool execution of the rendered pycisTarget command.
Runs when an oxo-flow binary is available (OXO env or PATH).
"""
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
ERRORS = []

PYCI_TEMPLATES = [
    "region_motif_enrichment_analysis_pycisTarget",
    "process_results_pycisTarget",
    "plot_enrichment_result_pycisTarget",
    "aggregate_pycisTarget",
    "visualize_pycisTarget",
]
RCI_TEMPLATES = [
    "gene_motif_enrichment_analysis_RcisTarget",
    "plot_enrichment_result_RcisTarget",
    "aggregate_RcisTarget",
    "visualize_RcisTarget",
]
PYCI_DB = "test/resources/enrichment_analysis/600regions_test.regions_vs_motifs.rankings.feather"
PYCI_ANNOT = "test/resources/enrichment_analysis/89_motifs_test.tbl"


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


def oxo_bin():
    candidate = os.environ.get("OXO") or shutil.which("oxo-flow")
    if candidate:
        resolved = shutil.which(candidate) or candidate
        if Path(resolved).exists():
            return resolved
    return None


def dry_json(oxo, overrides):
    cmd = [oxo, "--json", "dry-run", "main.oxoflow"] + overrides
    p = run(cmd)
    data = None
    if p.stdout.strip():
        try:
            data = json.loads(p.stdout)
        except json.JSONDecodeError:
            data = None
    return p, data


def plan_entries(data):
    return data.get("plan", []) if isinstance(data, dict) else []


def matching(entries, template):
    return [e for e in entries if template in e.get("name", "")]


def expect_branch(entries, templates, active):
    for t in templates:
        hits = matching(entries, t)
        check(bool(hits), "%s missing from dry-run plan" % t)
        if active:
            check(all(e.get("status") != "skip" for e in hits),
                  "gated branch %s should be active but was skipped" % t)
        else:
            check(all(e.get("status") == "skip" and "when condition false" in e.get("reason", "")
                      for e in hits),
                  "gated branch %s should be skipped by when=false" % t)


def test_default_gates():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; engine gated-branch tests skipped")
        return
    p, data = dry_json(oxo, [])
    check(p.returncode == 0, "default dry-run failed: %s%s" % (p.stdout, p.stderr))
    if data is None:
        check(False, "default dry-run did not return JSON: %s" % p.stdout[:300])
        return
    entries = plan_entries(data)
    check(len(entries) > 0, "default dry-run plan is empty")
    expect_branch(entries, PYCI_TEMPLATES, active=False)
    expect_branch(entries, RCI_TEMPLATES, active=False)
    check(any("aggregate_LOLA_LOLACore_ATAC" in e.get("name", "") for e in entries),
          "default plan missing baseline LOLA aggregate rule")


def test_pycistarget_branch_and_stub_execution():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; pycisTarget branch test skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        results = td / "results"
        overrides = [
            "pycistarget_db=" + str(ROOT / PYCI_DB),
            "path_to_motif_annotations=" + str(ROOT / PYCI_ANNOT),
            "result_path=" + str(results),
            "pycistarget_db_label=custom_label",
        ]
        p, data = dry_json(oxo, overrides)
        check(p.returncode == 0, "pycisTarget dry-run failed: %s%s" % (p.stdout, p.stderr))
        if data is None:
            check(False, "pycisTarget dry-run did not return JSON")
            return
        entries = plan_entries(data)
        expect_branch(entries, PYCI_TEMPLATES, active=True)
        expect_branch(entries, RCI_TEMPLATES, active=False)

        pyci = [e for e in entries if "pycisTarget" in e.get("name", "")]
        check(len(pyci) >= len(PYCI_TEMPLATES), "too few pycisTarget plan entries: %d" % len(pyci))
        for e in pyci:
            outputs = " ".join(e.get("outputs_expanded") or [])
            check("custom_label" in outputs,
                  "pycisTarget entry %s outputs lack configured label: %s" % (e.get("name"), outputs))
            cmd = e.get("command") or ""
            check("custom_label" in cmd,
                  "pycisTarget entry %s command lacks configured label" % e.get("name"))

        # annotation list must render as argparse nargs="*" tokens, no list literal
        rmotif = [e for e in pyci if "region_motif_enrichment_analysis_pycisTarget" in e["name"]]
        check(len(rmotif) >= 1, "no pycisTarget region_motif entry planned")
        for e in rmotif:
            cmd = e.get("command") or ""
            toks = shlex.split(cmd.replace("\\\n", " "))
            check("--annotations_to_use" in toks,
                  "pycisTarget command missing --annotations_to_use")
            if "--annotations_to_use" not in toks:
                continue
            i = toks.index("--annotations_to_use")
            vals = []
            for t in toks[i + 1:]:
                if t.startswith("--"):
                    break
                vals.append(t)
            expected = ["Direct_annot", "Motif_similarity_annot",
                        "Orthology_annot", "Motif_similarity_and_Orthology_annot"]
            check(vals == expected,
                  "pycisTarget annotations tokens %r != %r" % (vals, expected))
            check(not any("[" in v or "," in v or "]" in v for v in vals),
                  "pycisTarget annotation list punctuation leaked: %r" % vals)

        # custom annotations override must flow through
        ov2 = list(overrides) + ["pycistarget_annotations_to_use=Direct_annot Orthology_annot"]
        p2, data2 = dry_json(oxo, ov2)
        check(p2.returncode == 0, "pycisTarget custom-annotations dry-run failed: %s%s" % (p2.stdout, p2.stderr))
        if data2 is not None:
            rmotif2 = [e for e in plan_entries(data2)
                       if "region_motif_enrichment_analysis_pycisTarget" in e.get("name", "")]
            check(bool(rmotif2), "custom-annotations plan missing region_motif")
            if rmotif2:
                toks2 = shlex.split((rmotif2[0].get("command") or "").replace("\\\n", " "))
                i2 = toks2.index("--annotations_to_use")
                vals2 = []
                for t in toks2[i2 + 1:]:
                    if t.startswith("--"):
                        break
                    vals2.append(t)
                check(vals2 == ["Direct_annot", "Orthology_annot"],
                      "custom pycisTarget annotations not propagated: %r" % vals2)

        # Stub pycisTarget binary: real rendered command, success + fail-closed
        stub_bin = td / "bin"
        stub_bin.mkdir()
        record = td / "argv.json"
        stub = stub_bin / "pycistarget"
        stub.write_text(STUB_PYCISTARGET.replace("PYTHON", sys.executable), encoding="utf-8")
        stub.chmod(0o755)

        def execute(entry, fail=False):
            outputs = []
            for path in entry.get("outputs_expanded") or []:
                pth = Path(path)
                if not pth.is_absolute():
                    pth = ROOT / pth
                outputs.append(str(pth))
            env = os.environ.copy()
            env["PATH"] = str(stub_bin) + os.pathsep + env.get("PATH", "")
            env["STUB_PYCISTARGET_RECORD"] = str(record)
            env["STUB_PYCISTARGET_OUTPUTS"] = json.dumps(outputs)
            if fail:
                env["STUB_PYCISTARGET_FAIL"] = "1"
            if record.exists():
                record.unlink()
            proc = subprocess.run(entry["command"], shell=True, cwd=str(ROOT), env=env,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            rec = json.loads(record.read_text(encoding="utf-8")) if record.exists() else None
            return proc, rec, outputs

        # success on first planned region_motif instance
        proc, rec, outputs = execute(rmotif[0], fail=False)
        check(proc.returncode == 0, "stub pycisTarget success command failed: %s%s" % (proc.stdout, proc.stderr))
        check(rec is not None, "stub pycisTarget was not invoked")
        if rec is not None:
            check(rec.get("subcommand") == "cistarget", "pycisTarget subcommand wrong: %r" % rec.get("subcommand"))
            check(rec.get("annotations_to_use") == ["Direct_annot", "Motif_similarity_annot",
                                                     "Orthology_annot", "Motif_similarity_and_Orthology_annot"],
                  "stub pycisTarget parsed annotations wrong: %r" % rec.get("annotations_to_use"))
            check(rec.get("cistarget_db_fname", "").endswith(PYCI_DB.split("/")[-1]),
                  "pycisTarget DB argument wrong: %r" % rec.get("cistarget_db_fname"))
            check(rec.get("bed_fname", "").endswith(".bed"),
                  "pycisTarget BED argument wrong: %r" % rec.get("bed_fname"))
            check(rec.get("name"), "pycisTarget --name missing")
            check(rec.get("write_html") is True, "pycisTarget --write_html missing")
            check("custom_label" in rec.get("output_folder", ""),
                  "pycisTarget output folder lacks label: %r" % rec.get("output_folder"))
        for o in outputs:
            check(Path(o).exists() and Path(o).stat().st_size > 0,
                  "stub pycisTarget did not create expected output %s" % o)

        # fail-closed path with fresh result dir
        fail_results = td / "fail_results"
        fail_overrides = [
            "pycistarget_db=" + str(ROOT / PYCI_DB),
            "path_to_motif_annotations=" + str(ROOT / PYCI_ANNOT),
            "result_path=" + str(fail_results),
            "pycistarget_db_label=custom_label",
        ]
        pf, dataf = dry_json(oxo, fail_overrides)
        check(pf.returncode == 0, "pycisTarget fail-branch dry-run failed")
        fail_entries = [e for e in plan_entries(dataf)
                        if "region_motif_enrichment_analysis_pycisTarget" in e.get("name", "")]
        check(bool(fail_entries), "fail-branch plan missing region_motif")
        if fail_entries:
            proc2, rec2, outputs2 = execute(fail_entries[0], fail=True)
            check(proc2.returncode != 0,
                  "pycisTarget fail-closed wrapper returned success on tool failure")
            check(all(not Path(o).exists() for o in outputs2),
                  "pycisTarget fail-closed branch created output files")
            check("ERROR" in (proc2.stdout + proc2.stderr),
                  "pycisTarget fail-closed branch lacks an error message")


def test_rcistarget_branch():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; RcisTarget branch test skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        overrides = [
            "rcistarget_db_hg38_500bp_up_100bp_down_v10clust=" + str(ROOT / PYCI_DB),
            "rcistarget_motif_annot=" + str(ROOT / PYCI_ANNOT),
            "result_path=" + str(td / "results"),
        ]
        p, data = dry_json(oxo, overrides)
        check(p.returncode == 0, "RcisTarget dry-run failed: %s%s" % (p.stdout, p.stderr))
        if data is None:
            check(False, "RcisTarget dry-run did not return JSON")
            return
        entries = plan_entries(data)
        expect_branch(entries, RCI_TEMPLATES, active=True)
        expect_branch(entries, PYCI_TEMPLATES, active=False)
        rci = [e for e in entries if "RcisTarget" in e.get("name", "")]
        check(len(rci) >= len(RCI_TEMPLATES), "too few RcisTarget plan entries: %d" % len(rci))
        for e in rci:
            outputs = " ".join(e.get("outputs_expanded") or [])
            check("hg38_500bp_up_100bp_down_v10clust" in outputs,
                  "RcisTarget entry %s outputs lack fixed label: %s" % (e.get("name"), outputs))


def test_partial_gates():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; partial-gate test skipped")
        return
    cases = [
        ["pycistarget_db=" + str(ROOT / PYCI_DB)],
        ["path_to_motif_annotations=" + str(ROOT / PYCI_ANNOT)],
        ["rcistarget_db_hg38_500bp_up_100bp_down_v10clust=" + str(ROOT / PYCI_DB)],
        ["rcistarget_motif_annot=" + str(ROOT / PYCI_ANNOT)],
    ]
    for idx, ov in enumerate(cases):
        p, data = dry_json(oxo, ov)
        check(p.returncode == 0, "partial gate %d dry-run failed: %s%s" % (idx, p.stdout, p.stderr))
        if data is not None:
            entries = plan_entries(data)
            expect_branch(entries, PYCI_TEMPLATES, active=False)
            expect_branch(entries, RCI_TEMPLATES, active=False)


def test_both_branches():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; combined branch test skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        overrides = [
            "pycistarget_db=" + str(ROOT / PYCI_DB),
            "path_to_motif_annotations=" + str(ROOT / PYCI_ANNOT),
            "rcistarget_db_hg38_500bp_up_100bp_down_v10clust=" + str(ROOT / PYCI_DB),
            "rcistarget_motif_annot=" + str(ROOT / PYCI_ANNOT),
            "pycistarget_db_label=both_label",
            "result_path=" + str(Path(td) / "results"),
        ]
        p, data = dry_json(oxo, overrides)
        check(p.returncode == 0, "combined dry-run failed: %s%s" % (p.stdout, p.stderr))
        if data is not None:
            entries = plan_entries(data)
            expect_branch(entries, PYCI_TEMPLATES, active=True)
            expect_branch(entries, RCI_TEMPLATES, active=True)


STUB_PYCISTARGET = r'''#!PYTHON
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
if os.environ.get("STUB_PYCISTARGET_RECORD"):
    with open(os.environ["STUB_PYCISTARGET_RECORD"], "w") as fh:
        json.dump(record, fh)
if os.environ.get("STUB_PYCISTARGET_FAIL") == "1":
    sys.stderr.write("stub pycistarget forced failure\n")
    sys.exit(1)
for path in json.loads(os.environ.get("STUB_PYCISTARGET_OUTPUTS", "[]")):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("stub-output\n")
sys.exit(0)
'''




def _write_export_fixture(td, module_text):
    """Create a minimal export workflow that declares the full real config."""
    td = Path(td)
    shutil.copytree(ROOT / "scripts", td / "scripts")
    shutil.copytree(ROOT / "config", td / "config")
    module_text = re.sub(
        r"\n\[rules\.environment\]\nconda = \"[^\"]+\"\n", "\n", module_text)
    (td / "export.oxoflow").write_text(module_text, encoding="utf-8")
    main_text = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
    start = main_text.index("[config]") + len("[config]")
    end = main_text.index("\n[defaults]", start)
    config_section = main_text[start:end]
    (td / "main.oxoflow").write_text(
        '[workflow]\n'
        'name = "export-test"\n'
        'version = "0.1.0"\n'
        'description = "export test"\n'
        '[config]' + config_section + '\n\n'
        '[[include]]\n'
        'path = "export.oxoflow"\n',
        encoding="utf-8")


def test_export_effective_config_override():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; export override test skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        _write_export_fixture(td, (ROOT / "modules" / "export.oxoflow").read_text(encoding="utf-8"))
        custom_ann = td / "custom_annot.csv"
        custom_ann.write_text("name,features_path,background_name,background_path,group\nCUSTOM,foo,,,TEST\n",
                              encoding="utf-8")
        out_dir = td / "override_results"
        base_overrides = [
            "project_name=OverrideProj",
            "result_path=" + str(out_dir),
            "annotation=" + str(custom_ann),
        ]
        proc = subprocess.run(
            [oxo, "run", "main.oxoflow", "--skip-env-setup"] + base_overrides,
            cwd=str(td), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        check(proc.returncode == 0,
              "export override run failed: %s%s" % (proc.stdout, proc.stderr))
        exported = out_dir / "configs" / "OverrideProj_config.yaml"
        text = exported.read_text(encoding="utf-8") if exported.exists() else ""
        check(exported.exists() and "Effective runtime configuration" in text,
              "config_export did not write a runtime-effective YAML")
        check('project_name: "OverrideProj"' in text,
              "config_export did not reflect project_name override: %r" % text[:400])
        check('annotation: "%s"' % custom_ann in text,
              "config_export did not reflect annotation override")
        check("Corces_CellTypes" not in text,
              "config_export retained default project_name despite override")
        annot_out = out_dir / "configs" / "OverrideProj_annot.csv"
        ann_text = annot_out.read_text(encoding="utf-8") if annot_out.exists() else ""
        check(annot_out.exists() and ann_text == custom_ann.read_text(encoding="utf-8"),
              "annot_export did not copy the configured annotation override")
        check(ann_text != (ROOT / "config" / "annotation.csv").read_text(encoding="utf-8"),
              "annot_export copied the static template despite annotation override")

        # Incremental rerun on the SAME workdir/result path with changed config
        # overrides must re-run config_export and update the exported YAML.
        rerun_overrides = base_overrides + [
            "genome=mm10", "great_min_gene_set_size=7",
        ]
        proc2 = subprocess.run(
            [oxo, "run", "main.oxoflow", "--skip-env-setup"] + rerun_overrides,
            cwd=str(td), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        check(proc2.returncode == 0,
              "export override rerun failed: %s%s" % (proc2.stdout, proc2.stderr))
        text2 = exported.read_text(encoding="utf-8") if exported.exists() else ""
        check('genome: "mm10"' in text2 and "great_min_gene_set_size: 7" in text2,
              "config_export stayed stale after override rerun: %r" % text2[:500])
        check('genome: "hg38"' not in text2 and "great_min_gene_set_size: 0" not in text2,
              "config_export retained old override values after rerun")
        check("config_export" not in proc2.stdout or "already completed" not in proc2.stdout,
              "config_export was skipped as already completed on config override rerun")

OLD_EXPORT_MODULE = r'''[workflow]
name = "old-export-mutation"
version = "0.1.0"
description = "old static export mutation"

[[rules]]
name = "config_export"
input = ["config/config.yaml"]
output = ["{config.result_path}/configs/{config.project_name}_config.yaml"]
shell = "cp {input[0]} {output[0]}"

[[rules]]
name = "annot_export"
input = ["config/annotation.csv"]
output = ["{config.result_path}/configs/{config.project_name}_annot.csv"]
shell = "cp {input[0]} {output[0]}"
'''


def test_export_old_logic_mutation():
    oxo = oxo_bin()
    if not oxo:
        print("SKIP: oxo-flow binary unavailable; export mutation test skipped")
        return
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        _write_export_fixture(td, OLD_EXPORT_MODULE)
        custom_ann = td / "custom_annot.csv"
        custom_ann.write_text("name,features_path\nCUSTOM,foo\n", encoding="utf-8")
        out_dir = td / "override_results"
        proc = subprocess.run(
            [oxo, "run", "main.oxoflow", "--skip-env-setup",
             "project_name=OverrideProj", "result_path=" + str(out_dir),
             "annotation=" + str(custom_ann)],
            cwd=str(td), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        check(proc.returncode == 0,
              "old export mutation run failed: %s%s" % (proc.stdout, proc.stderr))
        exported = out_dir / "configs" / "OverrideProj_config.yaml"
        text = exported.read_text(encoding="utf-8") if exported.exists() else ""
        check("OverrideProj" not in text and "Corces_CellTypes" in text,
              "mutation: old static config copy did not reproduce the provenance mismatch")
        annot_out = out_dir / "configs" / "OverrideProj_annot.csv"
        ann_text = annot_out.read_text(encoding="utf-8") if annot_out.exists() else ""
        check(ann_text != custom_ann.read_text(encoding="utf-8"),
              "mutation: old annot_export unexpectedly copied the override annotation")



def main():
    for t in (test_default_gates,
              test_partial_gates,
              test_pycistarget_branch_and_stub_execution,
              test_rcistarget_branch,
              test_both_branches,
              test_export_effective_config_override,
              test_export_old_logic_mutation):
        t()
    if ERRORS:
        print("gated engine checks FAILED (%d issue(s))" % len(ERRORS))
        return 1
    print("gated engine checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
