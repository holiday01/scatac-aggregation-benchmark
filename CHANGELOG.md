# Changelog

## 1.3.1 — 2026-12-11

Three supporting analyses for the bone-marrow and argmax read-outs; earlier code and result tables unchanged.

- `analyses/donor_level/`: each of the ten bone-marrow donors analyzed alone, with its own cell types,
  RNA reference and RNA-informative genes (plan fixed before running; decision: supported, the CP10K
  mean and pooled CPM above the raw mean in 10 of 10 donors); `validate.py` reproduces every value with
  a separate implementation.
- `analyses/tie_sensitivity/`: ties in the per-gene maximum broken fractionally or excluded instead of
  by the first type, over 69 matrices (post hoc); no top share moved by more than 0.15 percentage points
  under the aggregation strategies.
- `analyses/count_recovery/`: recovered bone-marrow row sums against the deposited fragment counts
  (post hoc); no group of cells recovered at one half or one third of their counts.
- Data paths in these folders resolve under `$SCRNA_ATAC_BASE`; `analyses/INDEX.md`, CITATION.cff and
  .zenodo.json updated.

## 1.3.0 — 2026-12-11

Analyses of the practical-guide version of the article; earlier code and result tables unchanged.

- `analyses/depth_calibration/`: depth dependence of the gene counts and a depth-calibrated mean
  (plan fixed before running; decision: no exponent below 0.9, no-go).
- `analyses/ga_definitions/`: four gene-activity definitions against RNA (plan fixed before running;
  decision: no definition better than the gene body plus 2 kb), the deposited bone-marrow matrix
  against peak-based rebuilds (post hoc) and a circular upper bound from RNA-trained peak links.
- `analyses/gwas_celltype/`: blood-cell trait genes (GWAS Catalog, UK Biobank) mapped to bone-marrow
  cell types under each strategy, with height and random gene sets as negative controls (plan fixed
  before the associations were retrieved); the retrieved associations are stored in `gwas/`.
- `analyses/error_decomposition/`: diagnostic of gene-to-type assignment errors (plan fixed before
  running; not reported in the article); `edlib.py` is used by `ga_definitions/`.
- Paths in these folders resolve inside the repository (`tools/`, label files); data under
  `$SCRNA_ATAC_BASE`, GENCODE v38 from `$GENCODE_GTF`. Plans, reports and logs are unchanged.
- `data/`: GWAS Catalog accessions and checksum; README, CITATION.cff and .zenodo.json updated.

## 1.2.0 — 2026-11-30

The two checks of the article as a reusable function; analysis code and result tables unchanged.

- `tools/aggregation_checks.py`: top share against 1/k and against the coverage rank (median and
  mean) of the modal-argmax type, and a marker panel against a permutation null, for the raw,
  log-normalized, CP10K and pooled-CPM means and the coverage-matched control; Python function
  and command line.
- `tools/verify_aggregation_checks.py`: reproduces the top shares, modal types, coverage ranks and
  marker counts of `results/benchmark_aggregation.csv` (six matrices and the negative control) and
  `analyses/geo_survey/survey_benchmark.csv` (nine matrices) exactly, and their permutation p-values
  and coverage-matched shares closely.
- `tests/test_aggregation_checks.py`: synthetic tests.
- README: "Checking your own matrix".

## 1.1.0 — 2026-11-30

Survey of public datasets added; the code and result tables of 1.0.1 are unchanged.

- `analyses/geo_survey/`: survey of nine scATAC-seq and multiome matrices from five further
  public studies (GSE129785, GSE140203, GSE162170, GSE165837, GSE149683), with the plan written
  before the data were analysed (`PLAN.md`, including the changes made while reading the file
  formats and the analyses added after the first results), the download, matrix-construction,
  read-out and post hoc scripts, their result tables and `REPORT.md`.
- `tools/make_figures_v2.py`: Figure 5; figures 1-4 unchanged. Figure numbers can be given as
  arguments (`python3 tools/make_figures_v2.py 5`).
- `tools/report_numbers.py`: survey quantities.
- `data/`: survey accessions and checksums.

## 1.0.1 — 2026-11-11

Documentation, paths and run logs tidied; analysis code and result tables unchanged.

- Scripts import `tools/` from this repository; `tools/revision_analyses.py` writes to
  `results/revision/`; the real-tool comparison writes its intermediate files to
  `$REAL_TOOLS_WORK` (default `$SCRNA_ATAC_BASE/work/real_tools`).
- Script and report headers describe what each script does in this benchmark;
  `analyses/INDEX.md` lists the supporting analyses.
- `CITATION.cff` and README: Zenodo DOIs.

## 1.0.0 — 2026-11-11

First archived release: code and result tables for the benchmark of six aggregation
strategies on three cancer-associated datasets (GSE227265, GSE201336, GSE270148), 26
non-tumor tissues of GSE184462, and the matched RNA-ATAC datasets (10x PBMC and brain
multiome, GSE194122 bone marrow), with the supporting analyses in `analyses/`
(controlled coverage series, further transforms, deconvolution, real-tool paths,
independent marker panels, RNA-side analyses, real bulk samples).
