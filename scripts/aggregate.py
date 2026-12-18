#!/bin/env python

# load libraries
import os
import sys

from result_io import atomic_write_csv, write_empty_output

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

# Replace any stale output from a previous run before doing work; every exit
# path below leaves an empty or freshly written file.
write_empty_output(results_all_path)
if tool == "pycisTarget":
    write_empty_output(results_all_path.replace(".csv", ".motif_hits.csv"))
    write_empty_output(results_all_path.replace(".csv", ".cistromes.csv"))

# load results
nonempty_paths = [p for p in result_paths if os.stat(p).st_size != 0]
if not nonempty_paths:
    sys.exit(0)

import pandas as pd
results_list = list()
for result_path in nonempty_paths:
    tmp_name = os.path.basename(result_path).replace("_{}.csv".format(db),"")
    tmp_res = pd.read_csv(result_path, index_col=0)
    tmp_res['name'] = tmp_name
    results_list.append(tmp_res)

# concatenate all results into one results dataframe
result_df = pd.concat(results_list, axis=0)
if tool == "GREAT":
    result_df = result_df.drop(columns=["regions", "annotated_genes"], errors="ignore")

# save all enirchment results
atomic_write_csv(results_all_path, result_df)

# If pycistarget, then also save motif hits
if tool == "pycisTarget":
    hits_list = []
    cistrome_list = []

    for result_path in result_paths:
        if os.stat(result_path).st_size != 0:
            tmp_name = os.path.basename(result_path).replace("_{}.csv".format(db),"")

            hits_path = result_path.replace(".csv", ".motif_hits.csv")
            cistrome_path = result_path.replace(".csv", ".cistromes.csv")

            # add hits to results
            tmp_res = pd.read_csv(hits_path)
            tmp_res['name'] = tmp_name
            hits_list.append(tmp_res)

            # add cistrome to results
            tmp_res = pd.read_csv(cistrome_path)
            tmp_res['name'] = tmp_name
            cistrome_list.append(tmp_res)

    # concatenate all results into one results dataframe
    hits_df = pd.concat(hits_list, axis=0)
    atomic_write_csv(results_all_path.replace(".csv", ".motif_hits.csv"), hits_df)

    cistrome_df = pd.concat(cistrome_list, axis=0)
    atomic_write_csv(results_all_path.replace(".csv", ".cistromes.csv"), cistrome_df)
