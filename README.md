# oxo-flow-enrichment — Region set and gene set enrichment: LOLA, GREAT, pycisTarget and GSEA

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-enrichment-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-enrichment-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-enrichment-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-enrichment/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-enrichment/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Port of [`epigen/enrichment_analysis`](https://github.com/epigen/enrichment_analysis) @ `v3.0.1` — same tools and pinned tool versions, with the documented differences below (see [Deviations from upstream](#deviations-from-upstream)). Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run a complete region set and gene set enrichment analysis on the bundled
Corces demo dataset: region overlap enrichment (LOLA), genomic region
enrichment of annotated terms (rGREAT), region TFBS motif enrichment
(pycisTarget), gene TFBS motif enrichment (RcisTarget), and gene
over-representation analysis (ORA) and preranked GSEA (GSEApy). Every tool
applies its own multiple-test correction; the workflow then produces per-set
enrichment plots, per-group summary plots, and reproducibility exports
(`configs/` in the result directory, plus the declared `envs/` specification
via `oxo-flow report --versions-yml`).

> **Scope of the default graph (static blocks).** The rule graph is built from
> static blocks for the demo's two feature-set groups (`ATAC`, `RNA`) and its
> databases (`Azimuth_2023`, `Reactome`, `LOLACore`): group and database names
> are baked into rule names, output paths and commands, and
> `config/annotation.csv` is exported for reproducibility but is **not** read
> to generate rules. Feature-set paths inside the existing group slots are
> driven by `[config]`, but different groups or additional databases need
> edits to the module blocks — see
> [Adapting to your own data](#adapting-to-your-own-data-static-blocks).

### Can I use my own data without editing rules?

| Goal | Config-only? | What to do |
|---|---|---|
| Same two groups (`ATAC`/`RNA`) and same three database slots (`Azimuth_2023`, `Reactome`, `LOLACore`) | **Yes** | Replace paths and feature-set names in `[config]` (`region_beds`, `region_sets`, `all_region_sets`, `background_name`, `rnk_dir`, `rnk_sets`, `db_*`, `lola_db_LOLACore`); mirror every change in `config/config.yaml`; update `config/annotation.csv` for the exported record. See [Adapting to your own data](#adapting-to-your-own-data-static-blocks). |
| Different feature-set group name or additional group | **No** | Copy the group's `aggregate_*` and `visualize_*` blocks in `modules/aggregate.oxoflow` and `modules/visualize.oxoflow` and edit their rule names/paths/CLI args/report captions; add the feature sets to `config.region_sets` / `config.rnk_sets` — and every new **region** set also to `config.all_region_sets` (it drives the GREAT region-gene-association fan-out that downstream ORA/preranked rules consume). |
| Additional database or different database label | **No** | Add database config keys and copy the per-database rule blocks in `modules/*.oxoflow` (see the recipe under [Adapting to your own data](#adapting-to-your-own-data-static-blocks)). |
| Optional pycisTarget or RcisTarget motif analysis | **Yes** (existing slot) | Point `pycistarget_db` + `path_to_motif_annotations`, or the `rcistarget_*` keys, at your database files; see [Requirements](#3-requirements). |

The bundled Corces dataset under `test/data/` and `test/resources/` is a
worked example, not a general-purpose database layout.

## Installation

### 1. Install oxo-flow

Requires oxo-flow **>= 0.38.0** (`min_version` in `main.oxoflow`); the
workflow is tested with **v0.38.0**, which is the release pinned (with
SHA-256) in CI and in the install command below. The `report` annotations
themselves require 0.17.0+, and older engines are not supported for this port.

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.38.0
```

Alternatively, conda users may `conda install -c bioconda oxo-flow-cli`
(note: the bioconda package may lag behind releases; verify `oxo-flow
--version` is >= 0.38.0). Other platform binaries (Linux aarch64/armv7,
macOS arm64) are available on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-enrichment.git
cd oxo-flow-enrichment
```

### 3. Requirements

**Reference data** — the workflow consumes feature sets, not raw sequencing
reads. The defaults ship pointing at the small test kit committed under
`test/data/` and `test/resources/`, so `oxo-flow run main.oxoflow` works out
of the box. The graph is static: `region_sets`/`rnk_sets` and their paths are
`[config]` keys in `main.oxoflow`, while groups (`ATAC`, `RNA`) and databases
(`Azimuth_2023`, `Reactome`, `LOLACore`) are fixed in the module rule blocks.
Read [Adapting to your own data](#adapting-to-your-own-data-static-blocks)
before substituting your own groups or databases.

- `config/annotation.csv` — the upstream annotation table, kept and exported
  for reproducibility (`annot_export`) and documentation only. It is **not**
  parsed to build the graph: the port derived the default feature sets,
  groups and databases from it at port time and encoded them in `[config]`
  and the module blocks, so editing `annotation.csv` alone does not change
  the plan. Update it together with `[config]` for a faithful export.
- region BED files, one per region set (e.g. `Bcell_open_regions.bed`), plus a
  background BED (e.g. `all_regions.bed`) — under `test/data/CorcesATAC/`;
- ranked gene list CSVs, one per gene set (gene, score columns) — under
  `test/data/CorcesRNA/`;
- gene-set databases for GSEApy ORA — `db_Azimuth_2023` (JSON) and
  `db_Reactome` (GMT) — under `test/resources/enrichment_analysis/`;
- a LOLA region database for the genome of interest (e.g. LOLACore hg38) —
  under `test/resources/LOLACore/`;
- **pycisTarget (user-provided)**: the cisTarget rankings feather
  (`pycistarget_db`; supply any build's feather) and motif annotation table
  (`path_to_motif_annotations`)
  are databases you supply, exactly as upstream. Leave both empty (`""`, the
  default) and the motif rules are skipped; set both and they run. Sample
  input files for a local try-out
  (`600regions_test.regions_vs_motifs.rankings.feather` and
  `89_motifs_test.tbl`) are under `test/resources/enrichment_analysis/` and
  are not enabled by default. The output directory and database label (in
  plots, aggregates and summaries) follow `pycistarget_db_label` (default
  `hg38_screen_v10clust`); set it together with `genome`, `species` and
  `pycistarget_annotation_version` for a different build.
  `pycistarget_annotations_to_use` is a space-separated list of annotation
  columns passed after one `--annotations_to_use` flag (pycisTarget's
  argparse `nargs="*"` contract), and `pycistarget_term_col` must match its
  first entry. The optional pycisTarget branch is disabled by default and is
  not end-to-end live-verified; offline tests cover its argument expansion
  and fail-closed behavior.
- **RcisTarget (user-provided)**: the gene-motif rankings feather
  (`rcistarget_db_hg38_500bp_up_100bp_down_v10clust`) and the motif-to-TF
  annotation table (`rcistarget_motif_annot`), exactly as upstream. Leave
  both empty (`""`, the default) and the RcisTarget rules (analysis, plot,
  aggregate, visualize) are skipped; set both and they run on each region
  set's mapped genes (`GREAT/genes.txt`). The output directory/label remains
  `hg38_500bp_up_100bp_down_v10clust` regardless of the database path.
  The optional RcisTarget branch is disabled by default and is not
  end-to-end live-verified; offline tests cover its fail-closed
  error handling and empty-input behavior.
  Upstream also fans these analyses out over annotation rows ending in
  `.txt`; that `.txt` branch is not ported because oxo-flow 0.35 rejects a
  statically empty optional fan-out (E023) and the default annotation
  declares no `.txt` rows (see Fidelity).

**Compute** — up to 10 CPUs and 32 GB RAM per rule (defaults: 1 thread and
32 GB per rule; the pycisTarget rule uses 10 threads as upstream). `-j`
controls parallel rules, so peak memory is roughly `-j × 32 GB` (for example
`-j 4` can request ~128 GB). Pick `-j` to fit the host, or lower the
`[defaults]` `memory = "32000M"` value if your rules tolerate less.

**Tool delivery** — conda environments with pinned versions, exactly as
upstream declares them: five environments (`gene_enrichment_analysis`,
`pycisTarget`, `RcisTarget`, `region_enrichment_analysis`,
`visualization`) defined in `envs/*.yaml` and wired into `main.oxoflow`.
You need conda or mamba at runtime (e.g. `conda activate` with the conda
backend, or mamba). No containers are used.

## Usage

```bash
# 1. install oxo-flow >= 0.38.0 (see Installation)
# 2. optional: change result_path from the demo default test/results/enrichment_analysis
#    to a real output location (mirror it in config/config.yaml too)
# 3. validate and preview the plan (defaults use the bundled demo under test/):
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow
# 4. run the default graph
oxo-flow run main.oxoflow -j 4
# 5. run a subset
oxo-flow run main.oxoflow -t aggregate_LOLA_LOLACore_ATAC
```

### Configuration

Configuration lives in the `[config]` section of `main.oxoflow`: input data
paths, databases, pycisTarget/GREAT parameters, column-name mappings, and
summary-plot/annotation thresholds. Upstream nested dicts are flattened into prefixed
top-level keys (see the Fidelity section below). `config/config.yaml` mirrors
the checked-in defaults; the `config_export` rule renders the
runtime-effective configuration (including CLI/profile overrides) from the
engine checkpoint's `config_snapshot` into the result configuration YAML.

> **Edit both places.** `[config]` in `main.oxoflow` and `config/config.yaml`
> are a checked-in mirror. The `config_export` rule uses `config/config.yaml`
> as its key-order/type template and `test/run.sh` asserts that the two files
> match, so update **both** when you change any value (or run the test to
> catch drift before a real run). Values passed on the command line override
> the runtime config but do not rewrite either checked-in file.

Key defaults and units (the full annotated list is the `[config]` block in
`main.oxoflow` and `config/config.yaml`):

| Key(s) | Default | Unit / scale / effect |
|---|---|---|
| `result_path` | `test/results/enrichment_analysis` | Output root. Change this for real analyses; the demo default sits inside `test/`. |
| `project_name` | `Corces_CellTypes` | Names the prepared-database paths `resources/<project_name>/enrichment_analysis/...` and the exported `configs/<project_name>_config.yaml` / `<project_name>_annot.csv` files. |
| `genome`, `species` | `hg38`, `homo_sapiens` | Genome assembly passed to the GREAT and LOLA R scripts; `species` is passed to the motif-enrichment CLI (`--species`) and the export template (upstream derived species from the genome; ported as its own key). |
| `annotation` | `config/annotation.csv` | Exported documentation copy only; not read to build the DAG. |
| `region_beds`, `region_sets`, `all_region_sets`, `background_name` | `test/data/CorcesATAC`; `Bcell_open_regions`, `Ery_open_regions`; + `all_regions`; `all_regions` | Region BEDs: `{region_set}.bed` and `{background_name}.bed` in `region_beds`. |
| `rnk_dir`, `rnk_sets` | `test/data/CorcesRNA`; `Bcell_ranked`, `Ery_ranked` | Ranked gene CSVs: `{gene_set}.csv` (columns `gene`, `score`). |
| `db_Azimuth_2023`, `db_Reactome`, `lola_db_LOLACore` | paths under `test/resources/` | GSEApy JSON/GMT databases and LOLA region database directory. |
| `pycistarget_db`, `path_to_motif_annotations`, `rcistarget_db_*`, `rcistarget_motif_annot` | `""` (empty) | Empty disables the corresponding optional motif branch; set both keys of a branch to enable it. |
| `pycistarget_db_label` | `hg38_screen_v10clust` | Output/label directory for the configured pycisTarget database. |
| `great_mode`, `great_min_gene_set_size` | `basalPlusExt`, `0` | GREAT association mode; minimum gene-set size (`0` = no minimum). |
| `great_basal_upstream`, `great_basal_downstream`, `great_extension` | `5000`, `1000`, `1000000` | **bp** upstream/downstream of TSS for the basal region and maximum extension. |
| `great_map_associated_regions` | `1` | Number of top significant GREAT terms annotated with regions/genes: `0` = none; `-1` = all significant terms (`adjusted_p <= adjp_th_GREAT`); `n >= 1` = top `n` significant terms (default `1` annotates only the top term, not every region). Annotating all or many terms can be slow/large and may exceed Excel's 32,767-character cell limit. |
| `adjp_th_ORA_GSEApy`, `adjp_th_preranked_GSEApy` | `0.05`, `0.05` | **Summary-plot only** adjusted p-value cutoff (`adjusted_p <= threshold`): controls summary-plot stars and `specificTerms` selection; result CSVs are not filtered. |
| `adjp_th_GREAT`, `adjp_th_LOLA` | `0.01`, `0.01` | **Summary-plot only** adjusted p-value (BH) cutoff (`adjusted_p <= threshold`): controls summary-plot stars and `specificTerms` selection; `adjp_th_GREAT` also selects significant GREAT terms for `regions`/`annotated_genes` annotation. Result CSVs are not filtered. |
| `adjp_th_pycisTarget`, `adjp_th_RcisTarget` | `5`, `5` | **Summary-plot only** NES cutoff (not a p-value; `NES >= threshold`): controls summary-plot stars and `specificTerms` selection; result CSVs are not filtered. Motif calling uses the separate tool thresholds `pycistarget_nes_threshold` and `rcistarget_nesThreshold` (both `3`). |
| `adjp_cap`, `or_cap`, `nes_cap` | `4`, `5`, `5` | Summary-plot caps: `-log10(adjusted p)` (`adjp_cap` for ORA_GSEApy, preranked_GSEApy, GREAT, LOLA), `abs(log2(effect size))` (`or_cap` for ORA_GSEApy and LOLA odds ratios and GREAT `fold_enrichment_hyper`), and `abs(NES)` (`nes_cap` for preranked_GSEApy). pycisTarget/RcisTarget summary plots are not capped. |
| `top_terms_n`, `cluster_summary` | `5`, `1` | `top_terms_n`: top terms per feature set selected for summary plots. `cluster_summary`: `1` enables hierarchical clustering/reordering of summary-plot feature-set columns (when more than one); `0` disables column clustering only. Term rows are always hierarchically clustered/reordered when there is more than one, regardless of this flag. |
| `pycistarget_*` | see `[config]` | Includes tool NES threshold `pycistarget_nes_threshold` `3` (motif calling; distinct from summary-plot `adjp_th_pycisTarget` `5`), fraction overlap `0.4`, AUC `0.005`, rank `0.05`, annotation version `v10nr_clust`, space-separated `annotations_to_use`, `term_col = Direct_annot` (first annotation), motif-similarity FDR `0.001`. |
| `rcistarget_*` | see `[config]` | Includes tool NES threshold `rcistarget_nesThreshold` `3` (motif calling; distinct from summary-plot `adjp_th_RcisTarget` `5`), `aucMaxRank = 0.05 × ncol(motifRankings)` (after background re-ranking), gene ERN method `aprox`, max rank `5000`. |
| `[defaults]` `threads`, `memory` | `1`, `"32000M"` | Per-rule defaults; total memory scales with `-j`. |

> **Threshold scope.** `adjp_th_*` keys do not filter the per-tool result
> CSVs. They control summary-plot significance stars and `specificTerms`
> selection; `adjp_th_GREAT` additionally selects which significant terms
> receive `regions`/`annotated_genes` in the GREAT table. Motif calling uses
> the separate tool thresholds `pycistarget_nes_threshold` and
> `rcistarget_nesThreshold` (`3`), not the summary-plot cutoffs
> `adjp_th_pycisTarget`/`adjp_th_RcisTarget` (`5`).

### Outputs

By default results land under `{config.result_path}` =
`test/results/enrichment_analysis/` (override `result_path` for real runs).
The default graph (LOLA, GREAT, GSEApy ORA + preranked) produces:

```
test/results/enrichment_analysis/
├── Bcell_open_regions/
│   ├── GREAT/{genes.txt,region_gene_associations.csv,region_gene_associations.pdf}
│   ├── GREAT/Azimuth_2023/Bcell_open_regions_Azimuth_2023.csv|.png
│   ├── GREAT/Reactome/Bcell_open_regions_Reactome.csv|.png
│   ├── LOLA/LOLACore/Bcell_open_regions_LOLACore.csv|.png
│   ├── ORA_GSEApy/Azimuth_2023/Bcell_open_regions_Azimuth_2023.csv|.png
│   └── ORA_GSEApy/Reactome/Bcell_open_regions_Reactome.csv|.png
├── Ery_open_regions/                 # same per-feature-set layout
├── Bcell_ranked/preranked_GSEApy/
│   ├── Azimuth_2023/Bcell_ranked_Azimuth_2023.csv|.png
│   └── Reactome/Bcell_ranked_Reactome.csv|.png
├── Ery_ranked/preranked_GSEApy/
│   ├── Azimuth_2023/Ery_ranked_Azimuth_2023.csv|.png
│   └── Reactome/Ery_ranked_Reactome.csv|.png
├── all_regions/GREAT/                # background set: genes.txt + region-gene association
├── ATAC/                             # per-group aggregates + summary plots
│   ├── GREAT/{Azimuth_2023,Reactome}/ATAC_<db>_all.csv and ATAC_<db>_summary_{topTerms,specificTerms}.png
│   ├── LOLA/LOLACore/ATAC_LOLACore_all.csv and ATAC_LOLACore_summary_{topTerms,specificTerms}.png
│   └── ORA_GSEApy/{Azimuth_2023,Reactome}/ATAC_<db>_all.csv and ATAC_<db>_summary_{topTerms,specificTerms}.png
├── RNA/preranked_GSEApy/{Azimuth_2023,Reactome}/RNA_<db>_all.csv (+ RNA_<db>_summary_{topTerms,specificTerms}.png)
└── configs/
    ├── Corces_CellTypes_config.yaml  # runtime-effective config (or labelled template fallback)
    └── Corces_CellTypes_annot.csv    # copy of the documentation annotation
```

The `prepare_databases_*` rules write the prepared GSEApy GMTs at the
working-directory root, **outside** `result_path`:

```
resources/Corces_CellTypes/enrichment_analysis/{Azimuth_2023,Reactome}.gmt
```

Each per-feature-set `.csv` is the tool's enrichment table, `.png` is its plot;
per-group `*_all.csv` tables combine the feature sets, and the `*_summary_*.png`
plots summarize them. Zero-result runs still produce an explicit `<output>.empty`
marker beside a header-only/zero-byte output (see Deviations from upstream).
Rule blocks declare per-rule `log = "logs/rules/...log"` paths, but on the
pinned oxo-flow 0.38.0 local engine those files are not materialized (an
empty `logs/rules/` directory may be created). The engine run log is
`.oxo-flow/logs/oxo-flow.log` (rule stderr appears there for failed rules;
a successful rule's stderr is not written to the local run log — its tail
lives only in the checkpoint); per-rule `stderr_tail` / `stdout_tail` are
stored in `.oxo-flow/checkpoint.json` under `rule_runs.<rule>` (failed
rules are also listed in `failed_rules`).

Optional branches add only their own subdirectories when enabled:

- `pycisTarget`: `{region_set}/pycisTarget/{pycisTarget_db_label}/` HDF5, HTML,
  `*_<label>.csv`, `*.motif_hits.csv`, `*.cistromes.csv`, PNG, plus
  `ATAC/pycisTarget/{label}/` aggregates and summary plots. The aggregate rule
  declares all three outputs: `ATAC_<label>_all.csv`,
  `ATAC_<label>_all.motif_hits.csv`, and `ATAC_<label>_all.cistromes.csv`.
- `RcisTarget`: `{region_set}/RcisTarget/hg38_500bp_up_100bp_down_v10clust/`
  CSV + PNG, plus `ATAC/RcisTarget/...` aggregates and summary plots.

## Adapting to your own data (static blocks)

> **Before editing:** every `[config]` change belongs in **both**
> `main.oxoflow` and `config/config.yaml`; `test/run.sh` fails if they drift.
> Editing only `main.oxoflow` makes `config_export`/the mirror test disagree;
> editing only `config/config.yaml` leaves the actual run on old values.
> Editing `config/annotation.csv` alone changes nothing in the rule graph.

The port encodes the default Corces demo path as **static rule blocks**; it
does not dynamically fan out over `config/annotation.csv` or a database dict.
Use this checklist to avoid silent no-ops when changing data.

**What `[config]` controls (no module edits needed)**

- Feature-set names and paths within the existing group slots: `region_beds`
  (all `{region_set}.bed` files plus `{background_name}.bed` live in one
  directory), `region_sets`, `all_region_sets`, `background_name`, `rnk_dir`,
  `rnk_sets`. These drive per-feature-set rules, plots, aggregates and
  summaries.
- Database *file paths* inside the existing slots: `db_Azimuth_2023`,
  `db_Reactome`, `lola_db_LOLACore`,
  `pycistarget_db`, `pycistarget_db_label`,
  `path_to_motif_annotations`,
  `rcistarget_db_hg38_500bp_up_100bp_down_v10clust`,
  `rcistarget_motif_annot`. Replacing the file contents works; the pycisTarget
  output/label directory follows `pycistarget_db_label`, while the remaining
  database labels embedded in rule names and CLI args stay fixed.
- Parameters, thresholds, column names and caps (`pycistarget_*`,
  `rcistarget_*`, `great_*`, `cn_*`, `adjp_th_*`, `top_terms_n`, caps,
  `cluster_summary`, `project_name`, `genome`, `species`).

**What is baked into static blocks (requires module edits)**

- Groups `ATAC` and `RNA`: rule names, output directories/filenames, group
  CLI arguments and `report` captions are hard-coded in the 9 `aggregate_*`
  blocks (`modules/aggregate.oxoflow`) and the 9 `visualize_*` blocks
  (`modules/visualize.oxoflow`) — e.g. `aggregate_LOLA_LOLACore_ATAC`,
  `{config.result_path}/ATAC/...`, `--group ATAC`, `visualize_*_RNA`.
  Changing the `group` column in `config/annotation.csv` does nothing.
- Databases `Azimuth_2023`, `Reactome` and `LOLACore` (and the fixed
  pycisTarget/RcisTarget rule-name labels): rule names, output/input paths
  and DB CLI arguments are static in `modules/databases.oxoflow`,
  `modules/region_enrichment.oxoflow`, `modules/gene_enrichment.oxoflow`,
  `modules/motif_enrichment.oxoflow`, `modules/plots.oxoflow`,
  `modules/aggregate.oxoflow` and `modules/visualize.oxoflow`. pycisTarget
  output paths and labels are additionally driven by
  `pycistarget_db_label`, but its rule names still carry the historical
  `hg38_screen_v10clust` label. LOLA has only the `LOLACore`
  block; GREAT/ORA/preranked each have `Azimuth_2023` + `Reactome` blocks;
  `region_gene_association_GREAT` always uses `Azimuth_2023`.
- Feature-set *kinds*: region BEDs feed the region tools and mapped genes;
  ranked CSV gene lists feed preranked GSEA. Rows ending in `.txt` are not
  supported (see Fidelity).

**Recipes**

- *Replace data within the demo groups/databases*: update the paths/lists in
  `[config]` (`region_beds`, `region_sets`, `all_region_sets`,
  `background_name`, `rnk_dir`, `rnk_sets`, `db_*`, `lola_db_LOLACore`, ...),
  mirror the values in `config/config.yaml` (the exported config copy;
  `test/run.sh` asserts the mirror), update `config/annotation.csv` for the
  export, then run `oxo-flow validate`, `lint`, and `dry-run` to inspect the
  expanded plan. Minimal example (same `ATAC` slot, your own region sets): set
  `region_beds = "/path/to/my/beds"`, `region_sets = ["setA", "setB"]`,
  `all_region_sets = ["setA", "setB", "my_background"]`,
  `background_name = "my_background"` in both `[config]` and
  `config/config.yaml`, with `setA.bed`, `setB.bed` and `my_background.bed`
  in that directory.
- *Rename or add a feature-set group*: copy the group's `aggregate_*` and
  `visualize_*` blocks in `modules/aggregate.oxoflow` and
  `modules/visualize.oxoflow`, replacing the rule-name suffix, output
  directory/filenames, group CLI argument and `report` captions with the new
  group name; add the group's feature sets to `config.region_sets` /
  `config.rnk_sets`, and every new **region** set also to
  `config.all_region_sets`: the `region_gene_association_GREAT` scatter
  expands over `all_region_sets` (not `region_sets`), and the ORA/preranked
  rules read `<region_set>/GREAT/genes.txt`, so a region set missing from
  `all_region_sets` is never produced and the run fails on the missing
  input (with several groups at once, give each aggregate block
  its own per-group list/config pattern — currently every aggregate block
  expands over the full `region_sets`/`rnk_sets`). Add the BED/CSV files and
  update `config/annotation.csv` and `config/config.yaml`.
- *Add a database*: add a `prepare_databases_<DB>` block in
  `modules/databases.oxoflow` for GSEApy JSON/GMT databases, copy every
  per-database block for that tool family (GREAT, ORA, preranked, plots,
  aggregate, visualize; LOLA only has `region_enrichment_analysis_LOLA` plus
  plot/aggregate/visualize) with the new DB suffix, path and CLI argument,
  and add the `db_*` config key/value (mirrored in `config/config.yaml`). For
  pycisTarget, point `pycistarget_db` at the new feather
  and set `pycistarget_db_label` (plus `genome`/`species`/
  `pycistarget_annotation_version` as needed); for RcisTarget, point the
  existing config keys at new files or edit the single block's labels/output
  paths to rename the database dimension.

## Source

Ported from **[epigen/enrichment_analysis](https://github.com/epigen/enrichment_analysis)**,
version `v3.0.1` (MIT), commit `cd347fe1614985f30c8fa295aab94373890199dd`.
Upstream license: MIT. Created 2026-08-15; this workflow may lag behind
upstream releases — check the tag above and the fidelity table below for the
exact ported state. Upstream attribution is retained in
[NOTICE.md](NOTICE.md).

## Fidelity

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| prepare_databases | `prepare_databases_Azimuth_2023`, `prepare_databases_Reactome` | gseapy 1.1.3 | identical command; unsupported database extensions now fail closed (`exit 1`); database fan-out baked as static blocks (2 default-path databases) |
| region_enrichment_analysis_LOLA | `region_enrichment_analysis_LOLA` | bioconductor-lola 1.32.0 | identical command; post-processing preserves LOLA's Fisher-exact `oddsRatio` (no `b/c` overwrite) and computes BH `qValue`; stages a per-process scratch DB (copied metadata + symlinked region files) before `loadRegionDB` so LOLA's annotation-cache/sizes writes never touch the reference database (read-only/concurrent safe); database fan-out baked as static block (1 default-path database) |
| region_enrichment_analysis_GREAT | `region_enrichment_analysis_GREAT_Azimuth_2023`, `region_enrichment_analysis_GREAT_Reactome` | bioconductor-rgreat 2.4.0 | identical command; upstream `great_parameters` nested dict flattened into `great_*` config keys |
| region_gene_association_GREAT | `region_gene_association_GREAT` | bioconductor-rgreat 2.4.0 | identical command; uses the first database (Azimuth_2023) as upstream |
| region_motif_enrichment_analysis_pycisTarget | `region_motif_enrichment_analysis_pycisTarget` | pycistarget 1.1 | same tool/arguments except `--annotations_to_use` is rendered as space-separated names for its argparse `nargs="*"`, and the DB/output label follows `pycistarget_db_label`; upstream error-tolerance wrapper intentionally removed (the rule fails on error instead of touching empty outputs and exiting 0; see Deviations from upstream); threads=10 as upstream; optional branch tested offline only |
| process_results_pycisTarget | `process_results_pycisTarget` | pycistarget 1.1 | identical command; fails closed on a 0-byte HDF5 instead of emitting silent empty CSVs (see Deviations from upstream) |
| gene_motif_enrichment_analysis_RcisTarget | `gene_motif_enrichment_analysis_RcisTarget` + plot/aggregate/visualize `*_RcisTarget_*` blocks | bioconductor-rcistarget 1.20.0 | identical command/logic on success; when-gated on the user-provided rankings feather + motif annotation (both `""` by default); fans over region sets (via GREAT `genes.txt`); cisTarget exceptions fail the rule (see Deviations from upstream); upstream's `.txt` annotation-row fan-out is not ported (see note below the table) |
| gene_ORA_GSEApy | `gene_ORA_GSEApy_Azimuth_2023`, `gene_ORA_GSEApy_Reactome` | gseapy 1.1.3 | identical command; zero-result outputs are cleared/atomically replaced so stale rows cannot survive reruns; fans over region sets (via GREAT `genes.txt`); upstream's `.txt` annotation-row fan-out is not ported (see note below the table) |
| gene_preranked_GSEApy | `gene_preranked_GSEApy_Azimuth_2023`, `gene_preranked_GSEApy_Reactome` | gseapy 1.1.3 | identical command; zero-result outputs are cleared/atomically replaced so stale rows cannot survive reruns |
| plot_enrichment_result | `plot_enrichment_result_*` (9 blocks) | r-ggplot2 3.5.0, r-svglite 2.1.0 | same command; GSEApy `k/n` overlap strings are parsed explicitly (no `eval(parse())`) and dot size/coverage rank use the overlap count numerator `k`; upstream wildcard fan-out (tool × db × feature_set) baked as per-(tool,db) scatter blocks |
| aggregate | `aggregate_*` (9 blocks) | pandas 1.1.4 / 1.5.3 | identical logic; zero-result aggregate output is cleared/atomically replaced; upstream wildcards group/tool/db passed as CLI args; the per-group feature set list is gathered with `expand_inputs` (upstream `get_group_paths`) |
| visualize | `visualize_*` (9 blocks) | r-ggplot2 3.5.0, r-pheatmap 1.0.12 | identical command/logic; `cluster_summary` config key kept as upstream numeric flag |
| config_export | `config_export` | — | upstream dumps the in-memory config dict; the port renders the runtime-effective YAML from the engine checkpoint `config_snapshot` over the `config/config.yaml` template (labelled CHECKED-IN TEMPLATE FALLBACK if no checkpoint is available; config placeholders in the rule shell make override changes invalidate/re-run the export; mirror asserted by `test/run.sh`) |
| annot_export | `annot_export` | — | copies the configured `annotation` path (documentation-only checked-in template by default; does not drive the static rule graph — see Adapting to your own data) |
| env_export | engine-native export: `oxo-flow report --versions-yml <file> main.oxoflow` | — | oxo-flow ≥ 0.17.0 exports an nf-core-style versions.yml derived statically from the declared `envs/*.yaml` pins (one entry per rule, 42 entries), diffed in CI to catch undeclared dependency drift — the runtime `conda env export` itself is a Snakemake housekeeping step, not analysis logic |
| report rendering | `report` annotations (20 rules) | — | upstream's snakemake `report()` HTML book (figures embedded, categories/labels) has no oxo-flow equivalent; the caption half is ported as `report` annotations on all wrapped rules (needs oxo-flow 0.17.0+; rendered by the engine's rule-captions report section) |

Upstream annotation rows ending in `.txt` (raw gene lists analyzed by
`gene_ORA_GSEApy` and `gene_motif_enrichment_analysis_RcisTarget`) are not
ported: oxo-flow 0.35 rejects a statically empty optional fan-out
(validation error E023) and has no conditional scatter/include, and the
default annotation declares no `.txt` rows. The port's scope is the
region-set fan-out; see `metadata.json` excluded items.

### Deviations from upstream

- **pycisTarget failures are fail-closed.** Upstream wraps `pycistarget
  cistarget` in `|| { echo ...; touch {hdf5} {html}; exit 0; }`, so a failing
  tool leaves empty files that downstream `process_results_pycisTarget`,
  plots, aggregates and summaries report as success. The port removes that
  wrapper: the rule logs an error, exits nonzero, and writes no empty
  outputs; `process_results_pycisTarget.py` also exits nonzero (writing no
  CSVs) if handed a 0-byte HDF5. With pycisTarget left disabled (the
  default), none of these rules run. Unlike upstream, the annotation list is
  passed as space-separated names after one `--annotations_to_use` flag
  (matching pycisTarget's argparse `nargs="*"`; the upstream Python-list
  literal splits into malformed tokens) and the database path/label are
  parameterized via `pycistarget_db` (renamed from the build-specific
  `pycistarget_db_hg38_screen_v10clust`) and `pycistarget_db_label`. This
  optional branch is disabled by default and tested offline only; offline
  tests cover its argument expansion and fail-closed behavior.
- **LOLA odds ratio is preserved.** LOLA's `runLOLA()` already returns
  `oddsRatio` as the conditional MLE from `fisher.test(matrix(c(support, b,
  c, d), 2, 2), alternative="greater")`. The port keeps that column instead
  of overwriting it with `b/c` (which is not an odds ratio), and computes a
  deterministic BH `qValue` from `pValue`. The `pValue` conversion
  (`10^-pValueLog`) is unchanged from upstream.
- **LOLA uses a per-process scratch database.** LOLA 1.32.0's
  `loadRegionDB()` does not forward `useCache` to `readRegionSetAnnotation()`,
  which writes `simpleCache` `*_files.RData` and `sizes.txt` into each
  collection directory even with `useCache=FALSE`; direct loading therefore
  races across the two default region-set instances and fails on read-only
  reference trees. The port stages a per-process scratch DB (copied metadata +
  symlinked region files) and calls `loadRegionDB` on that scratch path, so
  LOLA's cache/sizes writes never touch the reference database, read-only
  reference paths work, and concurrent processes are isolated. The scratch is
  removed without following symlinks.
- **Zero-result reruns cannot retain stale rows and are explicitly marked.**
  Every producer clears its declared outputs/markers when a run starts and
  atomically writes non-empty results (removing any stale marker). A
  legitimate zero-result result is either a zero-byte early-exit file or a
  header-only/zero-row table (e.g. pycisTarget and R tools) **plus** an
  explicit sidecar `<output>.empty` marker with a reason; downstream
  consumers (`aggregate.py`, `enrichment_plot.R`, `overview_plot.R`,
  `gene_ORA_GSEApy.py`, `gene_enrichment_analysis_RcisTarget.R`) accept a
  zero-byte or header-only input only when that marker is present and
  otherwise fail closed (a bare zero-byte/zero-row file can be a
  truncated/failed write). R plot consumers also validate required schema
  columns on non-empty tables.
- **Reproducibility exports reflect runtime values.** `config_export` renders
  the engine checkpoint's post-override `config_snapshot` over the checked-in
  `config/config.yaml` template; if the checkpoint is unavailable it writes the
  template with an explicit `CHECKED-IN TEMPLATE FALLBACK` header rather than
  silently labelling defaults as effective. Its shell carries config
  dependency references for every `[config]` key so the engine invalidates and
  re-runs the export on an existing workdir when any override changes.
  `annot_export` copies the configured `annotation` path; the default
  `config/annotation.csv` is the checked-in documentation template and does
  not drive the static DAG.
- **GSEApy overlap strings are parsed explicitly.** `enrichment_plot.R`
  previously evaluated `Overlap`/`Tag` strings (`"k/n"`) with
  `eval(parse())`. The port parses the numerator and denominator explicitly
  (`parse_overlap_values` in `scripts/utils.R`, no arbitrary evaluation) and
  uses the numerator overlap count `k` for dot size and coverage ranking,
  matching the count-scale overlap columns of the other tools; the parsed
  denominator and ratio `k/n` are validated/available separately.
- **Unsupported database extensions fail closed.** `prepare_databases_GSEApy.py`
  now writes an error to stderr and exits `1` for anything other than `.gmt`
  or `.json`, instead of printing and returning success.
- **RcisTarget cisTarget exceptions fail closed.** Upstream catches any error
  from `cisTarget(...)`, prints diagnostics, creates an empty result file and
  exits 0. The port prints the diagnostics to stderr and exits nonzero without
  fabricating the result file. The explicit early exits for empty gene-set/
  background files or zero query/ranking overlap are retained from upstream
  as intentional empty-result paths (they print a message and write the
  marked empty result; downstream message plots and empty aggregates handle
  it); they are not used for tool errors.
- **Optional motif rule shells share fail-closed hardening.** Every gated
  pycisTarget/RcisTarget rule (`modules/motif_enrichment.oxoflow`,
  `modules/plots.oxoflow`, `modules/aggregate.oxoflow`,
  `modules/visualize.oxoflow`) runs under `set -euo pipefail`, sources
  `scripts/result_shell.sh`, creates a per-rule/per-instance `mktemp -d`
  scratch directory under `${TMPDIR:-/tmp}` with a function-form `cleanup()`
  `EXIT` trap, refuses to clear outputs when an input equals or lies inside a
  declared output, shape-safely clears only its own declared outputs and
  `.empty` markers (regular files, directories, and symlinks), validates
  published outputs fail-closed, and publishes staged tool outputs atomically
  without nested moves. The pycisTarget aggregate rule declares and validates
  its side outputs (`*.motif_hits.csv`, `*.cistromes.csv`), and
  `aggregate.py` loads/validates pycisTarget side inputs before publishing the
  main table so a missing side input cannot leave a partial aggregate.
- **Static blocks instead of dynamic fan-out.** Upstream builds rules from
  `annotation.csv` groups/feature sets and the local database dicts; the port
  encodes the default demo's groups (`ATAC`, `RNA`) and databases
  (`Azimuth_2023`, `Reactome`, `LOLACore`) as static blocks, and
  `config/annotation.csv` is exported but does not drive the DAG. See
  [Adapting to your own data](#adapting-to-your-own-data-static-blocks).
- **`.txt` annotation rows are not ported** (see above and `metadata.json`
  excluded items).

Script ports: upstream scripts run inside snakemake's `snakemake@input/...`
namespace; the port passes the same values as positional CLI arguments
(`scripts/*`), keeping analysis steps and success-path outputs equivalent
except for the documented fixes above (`result_io.py` adds atomic/empty
output writes).
`utils.R` is adapted from upstream: `evaltext` is replaced by the explicit
`parse_overlap_values`/`parse_overlap_count` parser. Fidelity conventions:
`{config.a.b}` nested access does not exist in oxo-flow — all upstream nested
config dicts (`great_parameters`, `pycistarget_parameters`,
`rcistarget_parameters`, `column_names`, `adjp_th`, caps) are flattened into
prefixed top-level keys; the pycisTarget `annotations_to_use` list is carried
as a space-separated string (pycisTarget argparse `nargs="*"`), and the
RcisTarget `motifAnnot_highConfCat` / `motifAnnot_lowConfCat` lists are
comma-joined strings (values contain no commas; split back to vectors inside
the R script).

## Test

```bash
bash test/run.sh
```

Runs `validate` + `lint` + `dry-run` against the released oxo-flow engine
(requires the `OXO` environment variable or `oxo-flow` on `PATH`) plus offline
static checks (`test/check_static.py`: documentation/metadata claims and
static-block scope, Markdown table validity, config/threshold/log/output
semantics tied to script behavior, fixture paths/no duplicate fixtures,
`config/config.yaml` mirror drift, pycisTarget/RcisTarget fail-closed
semantics, the shared gated-shell hardening pattern/helper/marker-header
sync, and env pin coverage), numeric/regression tests
(`test/test_numeric.py`, plus base-R
tests in `test/test_lola_or.R` and `test/test_plot_overlap.R` when `Rscript`
is available: LOLA Fisher odds-ratio fixture, two-run nonempty→empty output
clearing, GSEApy ORA/preranked parsing and zero-result behavior, overlap
`k/n` plotting data, unsupported-extension fail-closed, and pycisTarget
argument tokenization), executed branch tests (`test/test_branches.py`:
minimal stub R packages/Python modules run the real LOLA, RcisTarget,
`process_results_pycisTarget` and `enrichment_plot.R` scripts across success,
empty-input, zero-overlap/fail-closed, and malformed-input branches; GREAT
association-mapping modes and overview_plot row/column clustering, caps and
threshold scope are exercised through stubbed R packages and plot-data
capture; the pycisTarget aggregator branch is covered in `test_numeric.py`),
gated engine-plan tests (`test/test_gated_engine.py`: dry-run with
default-off branches disabled/enabled, configured DB label/paths/annotations,
rendered pycisTarget commands against a stub `pycistarget` CLI for success and
fail-closed behavior, default output-tree coverage against the README, and
rule-log location behavior against the README), and rendered gated-shell
tests (`test/test_gated_rendered.py`).

`test/test_gated_rendered.py` renders the production shells from an enabled
dry-run plan and executes all **14 gated rule instances** (2 region pycisTarget,
2 process_results_pycisTarget, 2 RcisTarget, 2 pycisTarget plots, 2 RcisTarget
plots, 1 pycisTarget aggregate, 1 RcisTarget aggregate, 1 pycisTarget summary,
1 RcisTarget summary). Every instance is exercised, not just the first scatter
instance, for:

- **14 success runs** with exact rendered argv/flag assertions against the
  upstream command arguments and stale regular-file/marker replacement;
- **95 failure/validation checks**: missing input, nonzero tool exit, tool exit
  0 without outputs, empty/unmarked output at every declared output position,
  corrupt/zero-byte HDF5 inputs, bare zero-byte gene input, cisTarget
  exceptions, malformed/bare-zero/header-only plot inputs, and
  missing/bare-zero/header-only pycisTarget aggregate side inputs;
- **14 input-inside-output guard-collision checks** (counted separately from
  failure/validation checks): output and marker sentinels are preserved and
  the tool is never invoked;
- **17 shell-helper probes**: defensive helper branches (invalid marker header,
  `require_nonempty`, input-inside-output and output-inside-input-directory
  guards, symlink-loop bound, missing staged source, destination-directory
  publish rejection, injected `cp`/`chmod`/`mv` failures with temp cleanup,
  and successful publish content/mode);
- **22 legitimate edge-branch runs**: process_results zero-row + nonempty
  rerun, RcisTarget zero-row + rerun, marked-empty genes/background and
  zero-overlap, marked-empty plot input, aggregate all-marked-empty + rerun,
  and overview marked-empty/single-query/no-significant-term message plots;
- **28 stale-shape checks** (2 per instance): directory- and symlink-shaped
  stale outputs/markers are cleared without following symlink targets;
- **64 mutation self-tests**: per instance the guard, clear-output, output
  validation, and `EXIT`-trap cleanup lines are individually removed from the
  rendered shell and the test asserts the mutation is detected; the 8 staged
  rules also mutate `publish_staged_file` removal. A mutation suite therefore
  proves each guard is load-bearing rather than merely present.

`pycistarget` is replaced by a deterministic argparse-compatible stub CLI and
RcisTarget by a deterministic stub R package; the real Python/R scripts are
executed when pandas and R (ggplot2/data.table/reshape2/pheatmap plus base R)
are available, with numeric/content assertions for CSV rows, RcisTarget stub
parameters (`nesThreshold=3`, `aucMaxRank=0.05*ncol`, `geneErnMethod`,
`geneErnMaxRank`, annotation categories), aggregate NES preservation, and PNG
signatures. When a real runtime is unavailable the rendered shells still run
with deterministic stub wrapper outputs and the script-level branches
(numeric, empty/corrupt edge and malformed-input checks) skip with an explicit
message (the same policy as the other branch tests); the success, failure,
guard, stale-shape and mutation counts above reflect a runtime with pandas
and R, while a host without them runs 14 success, 66 failure, 0 edge, 28 stale,
14 guard, 17 helper-probe and 64 mutation checks with 12 deterministic wrapper
fallbacks. Multi-output publish is sequential: a mid-publish I/O failure
exits nonzero with earlier files left in place (a rerun clears and republishes
all), and `aggregate.py` publishes its main table then side outputs without a
cross-file transaction. CI installs
Python/pandas and R so the script and engine branch tests execute;
the full ggplot2 rendering tests run when the R plotting dependencies are
installed. These tests do not make the optional motif branches end-to-end
live-verified: they execute rendered production shells and real scripts
against deterministic stubs/fixtures, while live runs still require the
user-provided pycisTarget/RcisTarget databases and annotations.

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `oxo-flow: command not found` or `min_version` error | Install oxo-flow >= 0.38.0 (see Installation) and run `oxo-flow --version`. |
| `config_export`/`test/run.sh` reports mirror drift | `[config]` in `main.oxoflow` and `config/config.yaml` disagree. Update both files; the exporter uses `config.yaml` as its template while the run reads `main.oxoflow`. |
| Editing `config/annotation.csv` does not change the plan | Expected: the rule graph is static. Edit `[config]`/module blocks; `annotation.csv` is export-only (see [Adapting to your own data](#adapting-to-your-own-data-static-blocks)). |
| Motif branch is skipped | Both keys of the branch must be non-empty: `pycistarget_db` + `path_to_motif_annotations`, or `rcistarget_db_hg38_500bp_up_100bp_down_v10clust` + `rcistarget_motif_annot`. Empty strings disable the branch. |
| pycisTarget rule fails or downstream CSVs are missing | The branch is fail-closed: a failing `pycistarget cistarget` or 0-byte HDF5 exits nonzero (no empty outputs are fabricated). Check the `pycistarget_db` feather, annotation table, `pycistarget_db_label`, `genome`/`species`, and the failure stderr in the console output, `.oxo-flow/logs/oxo-flow.log`, and `.oxo-flow/checkpoint.json` (`rule_runs.<rule>.stderr_tail`; declared `logs/rules/` files are not materialized by the pinned local engine). |
| `RcisTarget` fails after starting | cisTarget exceptions are fail-closed. Verify the rankings feather and motif annotation paths; the two explicit empty-input early exits are intentional. |
| `prepare_databases_*` fails | Only `.gmt` and `.json` database files are accepted (other extensions fail closed with exit 1). Check `db_*` paths. |
| `conda`/`mamba` not found when rules start | Tool delivery uses pinned conda environments in `envs/*.yaml`; keep `conda` or `mamba` on `PATH` (or activate an environment providing it). |
| Run is killed / OOMs | Per-rule default is 32 GB and `-j` multiplies it (`-j 4` ≈ 128 GB). Lower `-j` or lower `[defaults] memory` if appropriate. |

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); upstream (epigen/enrichment_analysis, MIT) license in
[LICENSE.upstream](LICENSE.upstream).

## Community

https://oxo-flow-community.github.io/
