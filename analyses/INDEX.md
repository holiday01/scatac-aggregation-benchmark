# Supporting analyses

Each folder holds its scripts, result tables and a REPORT.md (or README.md). Aggregation
functions are imported from `tools/benchmark_aggregation.py` throughout.

| folder | question |
|---|---|
| `depth_spread/` | how each strategy behaves when a coverage spread of 1- to 40-fold between cell types is imposed |
| `normalisers_and_ci/` | ten further transforms; cell-level bootstrap intervals |
| `multiome/` | agreement with RNA from the same nuclei and annotation accuracy (10x PBMC multiome) |
| `normal_tissues/` | 26 non-tumor tissues (GSE184462), brain multiome, ten-donor bone-marrow multiome |
| `deconvolution/` | NNLS deconvolution with references built by each strategy |
| `real_tools/` | what Seurat, Signac, scanpy and SnapATAC2 return on their documented paths |
| `practice_survey/` | how published studies summarize gene activity per cell type |
| `independent_markers/` | marker concordance with markers from independent atlases |
| `rna_sensitivity/` | RNA reference variants; the same comparison on RNA from the same nuclei |
| `real_bulk/` | deconvolution of real bulk ATAC-seq with flow-cytometry proportions |
| `geo_survey/` | coverage spread and the raw-mean excess in nine public matrices from five further studies (plan fixed before the data were analysed) |
| `depth_calibration/` | whether gene counts grow with per-cell depth with an exponent below one and whether a depth-calibrated mean would do better than the CP10K mean (plan fixed before running) |
| `ga_definitions/` | four gene-activity definitions compared against RNA (plan fixed before running); the deposited bone-marrow matrix against matrices rebuilt from peaks (post hoc); a circular upper bound from peak links learned on RNA (not reported in the article) |
| `gwas_celltype/` | to which bone-marrow cell types the genes of blood-cell traits map under each strategy, with height and random gene sets as negative controls (plan fixed before the associations were retrieved) |
| `error_decomposition/` | where errors in assigning genes to cell types come from (plan fixed before running; not reported in the article); its `edlib.py` is shared with `ga_definitions/` |
| `tie_sensitivity/` | whether breaking ties in the per-gene maximum by the first type moves any reported top share, modal type or agreement with RNA (post hoc; 69 matrices) |
| `count_recovery/` | whether the integer counts recovered from the deposited bone-marrow matrix could be a fraction of the true counts in some cells (recovered row sum against deposited fragment counts; post hoc) |
| `donor_level/` | whether linear-scale normalization raises agreement with RNA in each of the ten bone-marrow donors analyzed alone, with its own types, RNA reference and informative genes (plan fixed before running) |

The four folders above were written on the author's server under `apbc2026/journal_version/<folder>/`.
Their `PLAN.md`, `PLAN_FROZEN`, `REPORT.md` and logs are kept unchanged (the SHA-256 of each plan is
recorded in `PLAN_FROZEN`), so paths in them refer to that layout. In the code, `tools/` and the
label files resolve inside this repository, data are read under `$SCRNA_ATAC_BASE` and the GENCODE
v38 annotation from `$GENCODE_GTF`; `bash run_all.sh` in each folder runs it with `$PY` (default `python3`).
