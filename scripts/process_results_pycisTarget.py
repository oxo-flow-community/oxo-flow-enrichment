# libraries
import os
import sys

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

# reformat
results_df.index.name = "motif"
results_df.reset_index(inplace=True)
results_df["description"] = results_df["motif"] + "(" + results_df[term_col] + ")"

# save motif enrichments as CSV for downstream processing and plotting
results_df.to_csv(motif_csv_path)

# Save motif hits
motifs_df = pd.DataFrame(results[region_set_name].motif_hits)
motifs_df["database"] = motifs_df["database"].apply(
    lambda x: ";".join(x) if type(x) == list else ""
)
motifs_df["region_set"] = motifs_df["region_set"].apply(
    lambda x: ";".join(x) if type(x) == list else ""
)
motifs_df.to_csv(hits_csv_path)

# Save cistrome hits
cistrome_df = pd.DataFrame(results[region_set_name].cistromes)
cistrome_df["database"] = cistrome_df["database"].apply(
    lambda x: ";".join(x) if type(x) == list else ""
)
cistrome_df["region_set"] = cistrome_df["region_set"].apply(
    lambda x: ";".join(x) if type(x) == list else ""
)
cistrome_df.to_csv(cistrome_csv_path)
