# Changelog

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
