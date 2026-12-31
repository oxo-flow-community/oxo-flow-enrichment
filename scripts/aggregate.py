#!/bin/env python

# load libraries
import os
import sys

from result_io import (atomic_write_csv, clear_output, validate_result_input,
                       write_empty_output)

# Port of upstream workflow/scripts/aggregate.py.
# snakemake.input['enrichment_results'] (a list), snakemake.output['results_all']
# and snakemake.wildcards['group'|'tool'|'db'] become CLI arguments
# <result_paths...> --out <results_all> --group <group> --tool <tool> --db <db>.

# configs

# input
argv = sys.argv[1:]
args = {arg: None for arg in ["--out", "--group", "--tool", "--db"]}
result_paths = []
i = 0
while i < len(argv):
    if argv[i] in args:
        args[argv[i]] = argv[i + 1]
        i += 2
    else:
        result_paths.append(argv[i])
        i += 1

# output
results_all_path = args["--out"]

# parameters
group = args["--group"]
tool = args["--tool"]
db = args["--db"]

dir_results = os.path.dirname(results_all_path)
if dir_results and not os.path.exists(dir_results):
    os.makedirs(dir_results, exist_ok=True)

# Remove any stale output/marker from a previous run before doing work.
clear_output(results_all_path)
if tool == "pycisTarget":
    clear_output(results_all_path.replace(".csv", ".motif_hits.csv"))
    clear_output(results_all_path.replace(".csv", ".cistromes.csv"))

# Load results.  A zero-byte input is legitimate only when the producer wrote
# its explicit .empty marker; a bare zero-byte file is a truncated/failed
# write and must fail closed.
nonempty_paths = []
for result_path in result_paths:
    if validate_result_input(result_path, "enrichment result"):
        nonempty_paths.append(result_path)
if not nonempty_paths:
    write_empty_output(results_all_path, "all enrichment inputs are legitimately empty")
    if tool == "pycisTarget":
        write_empty_output(results_all_path.replace(".csv", ".motif_hits.csv"),
                           "all enrichment inputs are legitimately empty")
        write_empty_output(results_all_path.replace(".csv", ".cistromes.csv"),
                           "all enrichment inputs are legitimately empty")
    sys.exit(0)

import pandas as pd
results_list = list()
for result_path in nonempty_paths:
    tmp_name = os.path.basename(result_path).replace("_{}.csv".format(db),"")
    tmp_res = pd.read_csv(result_path, index_col=0)
    if tmp_res.shape[0] == 0:
        raise ValueError("enrichment result '%s' has a header but no rows; "
                         "possible truncated write" % result_path)
    tmp_res['name'] = tmp_name
    results_list.append(tmp_res)

# concatenate all results into one results dataframe
result_df = pd.concat(results_list, axis=0)
if tool == "GREAT":
    result_df = result_df.drop(columns=["regions", "annotated_genes"], errors="ignore")

# For pycisTarget, validate and load the side inputs BEFORE publishing any
# output, so a missing/corrupt motif-hits or cistromes input fails closed
# without leaving a partial results_all CSV behind.
hits_list = []
cistrome_list = []
if tool == "pycisTarget":
    for result_path in result_paths:
        if validate_result_input(result_path, "enrichment result"):
            tmp_name = os.path.basename(result_path).replace("_{}.csv".format(db), "")

            hits_path = result_path.replace(".csv", ".motif_hits.csv")
            cistrome_path = result_path.replace(".csv", ".cistromes.csv")

            # add hits to results when non-empty; validate marker semantics
            if validate_result_input(hits_path, "pycisTarget motif-hits result"):
                tmp_res = pd.read_csv(hits_path)
                if tmp_res.shape[0] == 0:
                    raise ValueError("pycisTarget motif-hits '%s' has no rows; "
                                     "possible truncated write" % hits_path)
                tmp_res['name'] = tmp_name
                hits_list.append(tmp_res)

            if validate_result_input(cistrome_path, "pycisTarget cistromes result"):
                tmp_res = pd.read_csv(cistrome_path)
                if tmp_res.shape[0] == 0:
                    raise ValueError("pycisTarget cistromes '%s' has no rows; "
                                     "possible truncated write" % cistrome_path)
                tmp_res['name'] = tmp_name
                cistrome_list.append(tmp_res)

# save all enrichment results
atomic_write_csv(results_all_path, result_df)

# If pycistarget, then also save motif hits and cistromes
if tool == "pycisTarget":
    side_out = results_all_path.replace(".csv", ".motif_hits.csv")
    cis_out = results_all_path.replace(".csv", ".cistromes.csv")
    if hits_list:
        atomic_write_csv(side_out, pd.concat(hits_list, axis=0))
    else:
        write_empty_output(side_out, "no non-empty pycisTarget motif-hits inputs")
    if cistrome_list:
        atomic_write_csv(cis_out, pd.concat(cistrome_list, axis=0))
    else:
        write_empty_output(cis_out, "no non-empty pycisTarget cistromes inputs")
