# libraries
import os
import sys

from result_io import clear_output, write_csv_result

# Port of upstream workflow/scripts/process_results_pycisTarget.py.
# snakemake.input['motif_hdf5'], snakemake.output['motif_csv'|'hits_csv'|
# 'cistrome_csv'], snakemake.wildcards['region_set'] and
# snakemake.config["pycistarget_parameters"]["annotations_to_use"][0] become
# positional CLI arguments <motif_hdf5> <motif_csv> <hits_csv> <cistrome_csv>
# <region_set_name> <term_col>.

# input
motif_hdf5_path = sys.argv[1]

# output
motif_csv_path = sys.argv[2]
hits_csv_path = sys.argv[3]
cistrome_csv_path = sys.argv[4]
# parameters
region_set_name = sys.argv[5]
term_col = sys.argv[6]

# Clear stale outputs/markers from an earlier run before doing work; every
# success path below writes atomically and adds a marker for zero-row frames.
clear_output(motif_csv_path)
clear_output(hits_csv_path)
clear_output(cistrome_csv_path)

# Fail closed on an empty HDF5: upstream quietly emitted empty result CSVs
# here (the pycisTarget rule's error wrapper touched an empty HDF5/HTML and
# exited 0). With that wrapper removed, a 0-byte HDF5 means pycisTarget did
# not produce usable output; never let downstream rules treat it as success.
if os.path.getsize(motif_hdf5_path) == 0:
    sys.stderr.write(
        "ERROR: pycisTarget HDF5 output '%s' is empty (0 bytes); refusing to "
        "emit empty result tables\n" % motif_hdf5_path
    )
    sys.exit(1)

import pandas as pd
import pycistarget
from pycistarget.input_output import read_hdf5

# load pycisTarget results from hdf5
results = read_hdf5(motif_hdf5_path)

# extract results
results_df = results[region_set_name].motif_enrichment

# reformat (tolerate an empty motif_enrichment frame with missing columns)
results_df.index.name = "motif"
results_df.reset_index(inplace=True)
if "motif" not in results_df.columns:
    results_df["motif"] = []
if term_col not in results_df.columns:
    results_df[term_col] = []
results_df["description"] = results_df["motif"] + "(" + results_df[term_col] + ")"

# save motif enrichments as CSV for downstream processing and plotting
write_csv_result(motif_csv_path, results_df, index=True,
                 reason="pycisTarget returned zero-row motif enrichment")

# Save motif hits
motifs_df = pd.DataFrame(results[region_set_name].motif_hits)
if "database" in motifs_df.columns:
    motifs_df["database"] = motifs_df["database"].apply(
        lambda x: ";".join(x) if type(x) == list else ""
    )
if "region_set" in motifs_df.columns:
    motifs_df["region_set"] = motifs_df["region_set"].apply(
        lambda x: ";".join(x) if type(x) == list else ""
    )
write_csv_result(hits_csv_path, motifs_df, index=True,
                 reason="pycisTarget returned zero-row motif hits")

# Save cistrome hits
cistrome_df = pd.DataFrame(results[region_set_name].cistromes)
if "database" in cistrome_df.columns:
    cistrome_df["database"] = cistrome_df["database"].apply(
        lambda x: ";".join(x) if type(x) == list else ""
    )
if "region_set" in cistrome_df.columns:
    cistrome_df["region_set"] = cistrome_df["region_set"].apply(
        lambda x: ";".join(x) if type(x) == list else ""
    )
write_csv_result(cistrome_csv_path, cistrome_df, index=True,
                 reason="pycisTarget returned zero-row cistromes")
