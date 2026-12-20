#!/bin/env python

# load libraries
import os
import sys

from result_io import (atomic_write_csv, clear_output,
                       validate_result_input, write_empty_output)

# Port of upstream workflow/scripts/gene_ORA_GSEApy.py.
# snakemake.input['query_genes'|'background_genes'|'database'],
# snakemake.output['result_file'] and snakemake.params['database'] become
# positional CLI arguments <query_genes> <background_genes> <database>
# <result> <db>.

# # utils for manual odds ratio calculation -> not used anymore
# def overlap_converter(overlap_str, bg_n, gene_list_n):
#     overlap_n, gene_set_n = str(overlap_str).split('/')
#     return odds_ratio_calc(bg_n, gene_list_n, int(gene_set_n), int(overlap_n))

# def odds_ratio_calc(bg_n, gene_list_n, gene_set_n, overlap_n):
#     import scipy.stats as stats
#     table=np.array([[gene_set_n, bg_n-gene_set_n],[overlap_n, gene_list_n-overlap_n]])
#     oddsratio, pvalue = stats.fisher_exact(table)
#     return (1/oddsratio)


# configs

# input
query_genes_path = sys.argv[1]
background_genes_path = sys.argv[2]
database_path = sys.argv[3]

# output
result_path = sys.argv[4]

# parameters
db = sys.argv[5]

dir_results = os.path.dirname(result_path)

if dir_results and not os.path.exists(dir_results):
    os.makedirs(dir_results, exist_ok=True)

# Clear any stale result/marker from an earlier run; all zero-result/early
# exits write an explicit empty-result marker and the success path atomically
# replaces the output (clearing the marker).
clear_output(result_path)

# check if genes file exists & load or handle exception
if os.path.exists(query_genes_path):
    if not validate_result_input(query_genes_path, "query genes"):
        gene_list = []
    else:
        with open(query_genes_path, "r", encoding="utf-8") as genes:
            gene_list = [line.strip() for line in genes if line.strip()]
else:
    with open(os.path.join(dir_results, "no_genes_found.txt"), "w") as f:
        f.write('no genes found')
    write_empty_output(result_path, "query genes file missing")
    sys.exit(0)

# load background genes (zero-byte is accepted only with the producer marker)
if not validate_result_input(background_genes_path, "background genes"):
    background = []
else:
    with open(background_genes_path, "r", encoding="utf-8") as bg_file:
        background = [line.strip() for line in bg_file if line.strip()]

# move on if query-genes are empty
if len(gene_list) == 0:
    write_empty_output(result_path, "empty query gene list")
    sys.exit(0)

# load database .pkl file
# with open(enrichr_databases, 'rb') as f:
#     db_dict = pickle.load(f)
# with open(database_path) as json_file:
#     db_dict = json.load(json_file)

# load database GMT file
import gseapy as gp
db_dict = gp.parser.read_gmt(database_path)

# convert gene lists and database to upper case
gene_list=[str(x).upper() for x in list(gene_list)]
background=[str(x).upper() for x in list(background)]
db_dict = {key: [ele.upper() for ele in db_dict[key] ] for key in db_dict}

# count number of background genes for odds-ratio calculation
# bg_n = len(background)

# if background-genes are empty provide number of genes as 20,000 as heuristic
# this excpetion only occurs if background region set exceeds 500,000 regions
if len(background)==0:
    background = 20000

# perform ORA (hypergeometric test) in database using GSEApy (barplots are generated automatically)
try:
    res = gp.enrich(gene_list=gene_list,
                     gene_sets=db_dict,
                     background=background,
                     outdir=None,#os.path.join(dir_results),
                     top_term=25,
                     cutoff=0.05,
                     format='png',
                     verbose=True,
                    ).res2d
except ValueError:
    print("Result is empty")
    import pandas as pd
    res = pd.DataFrame()

# move on if result is empty, recording an explicit legitimate-empty marker
if res.shape[0] == 0:
    write_empty_output(result_path, "GSEApy returned no enriched terms")
    sys.exit(0)

# annotate used gene set
res['Gene_set'] = db

# odds ratio calculation -> results still differ, but correlation is >0.99 and with large OR values the difference shows up at third decimal place
# gene_list_n=len(gene_list)
# res['Odds Ratio'] = res['Overlap'].apply(overlap_converter, args=(bg_n, gene_list_n))

# make column names language agnostic (i.e., R compatible)
column_names = list(res.columns.values)
column_names = [col.replace(" ","_") for col in column_names]
column_names = [col.replace("-","_") for col in column_names]
res.columns = column_names

# separate export
atomic_write_csv(result_path, res)
