# Aggregation scale and library-size-associated variation in scATAC-seq gene-activity profiles

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24136908.svg)](https://doi.org/10.5281/zenodo.24136908)

Analysis code and derived result tables for a comparison of the scales on which
single cells are aggregated into per-cell-type gene-activity profiles.

This repository holds **code and result tables only**. It contains no manuscript
text and no figure image files; the figures are regenerated from the scripts and
the tables below.

## What is here

```
tools/      matrix construction, benchmark, supplementary analyses, figure generation,
            report_numbers.py, which recomputes every reported quantity, and
            aggregation_checks.py, the two checks as a reusable function
tests/      synthetic tests of aggregation_checks.py
scripts/    gene-activity matrix construction from the deposited GEO files
results/    derived tables that every reported number is computed from,
            including results/revision/
analyses/   supporting analyses, each with its scripts, tables and a REPORT.md
data/       accessions and checksums (no data files are stored here, except the GWAS
            Catalog associations of analyses/gwas_celltype/)
```

## Checking your own matrix

`tools/aggregation_checks.py` runs the two checks of the article on any labelled single-cell
matrix (cells x genes; counts or non-negative scores, not a scaled matrix):

1. **top share**: the share of genes whose maximum over cell types falls in the type holding the
   most maxima, read against the uniform share 1/k and against where that type ranks in per-cell
   coverage, by median and by mean;
2. **marker panel**: how many markers peak in their own cell type, against a permutation null.

Both are reported for the raw, log-normalized, CP10K and pooled-CPM means and, for integer
counts, a coverage-matched control, so the difference from the linear-scale references shows how
much of the pattern follows coverage.

```bash
python3 tools/aggregation_checks.py matrix.h5ad --labels cell_type --coverage n_fragment \
    --markers markers.csv --min-cells 100 --out mycheck
```

```python
import sys; sys.path.insert(0, "tools")
from aggregation_checks import run_checks, checks_from_anndata
rep = run_checks(X, labels, genes=genes, markers={"CD3E": "T cell", "MS4A1": "B cell"}, coverage=n_fragments)
print(rep.summary())          # rep.table, rep.coverage, rep.markers are data frames
```

`markers.csv` has columns `gene,target`; a target may list several types separated by `|`.
Coverage defaults to the row sums of the matrix; fragments per cell are better where available.
The function needs numpy, scipy and pandas (anndata for the command line).
`tools/verify_aggregation_checks.py` shows that it reproduces `results/benchmark_aggregation.csv`
and `analyses/geo_survey/survey_benchmark.csv`; `tests/test_aggregation_checks.py` holds
synthetic tests (`python3 tests/test_aggregation_checks.py`).

## Datasets

| accession | tissue | note |
|---|---|---|
| GSE227265 | primary liver cancer | 13 hepatocellular tumours of 16 patients used, one per patient |
| GSE201336 | colorectal | six colon specimens from one donor with familial adenomatous polyposis (one carcinoma, three polyps, two unaffected mucosae per GEO), unsorted tissue nuclei |
| GSE270148 | non-small-cell lung cancer | CD45-positive bead-enriched nuclei; eight of nine tumour samples used |
| 10x `pbmc_granulocyte_sorted_10k` | PBMC multiome | RNA and ATAC in the same nuclei, one donor |
| GSE184462 (adult samples) | 26 non-tumor tissues | human chromatin accessibility atlas, 72 fragment files, depositors' cell-type labels |
| 10x `human_brain_3k` | brain multiome | RNA and ATAC in the same nuclei, one donor, labels from RNA only |
| GSE194122 (multiome) | bone marrow | ten donors, 13 batches; gene-activity matrix as deposited by its authors |
| Zenodo [10.5281/zenodo.12571947](https://doi.org/10.5281/zenodo.12571947) | PBMC bulk ATAC-seq | five samples with flow-cytometry proportions (EPIC-ATAC study), used for real-bulk deconvolution |
| GSE129785 (survey) | human hematopoiesis, 10x scATAC-seq | fragment files of the twelve hematopoiesis samples within the survey's size limit; depositors' cluster labels |
| GSE140203 (survey) | mouse skin, SHARE-seq | GSM4156597 fragment file and cell-type labels |
| GSE162170 (survey) | human fetal cortex, 10x scATAC-seq and Multiome | deposited peak counts and cluster labels (RNA-derived for the Multiome cells) |
| GSE165837 (survey) | human adult heart, snATAC-seq | deposited peak matrix and cluster labels |
| GSE149683 (survey) | human fetal cerebellum, pancreas, spleen and stomach, sci-ATAC-seq3 | deposited Seurat objects (gene-level counts) and the metadata of cells kept after the depositors' doublet filtering |

Marker genes for `analyses/independent_markers/` come from CellTypist models (celltypist 1.7.1)
trained on independent atlases; see that folder's REPORT.md.

No new data were generated.

## Citation

Each release of this repository is archived on Zenodo; please cite the archived
version (metadata in `CITATION.cff` and `.zenodo.json`). The DOI
https://doi.org/10.5281/zenodo.24136908 resolves to the latest release, and the
Zenodo record lists the DOI of every version.

## Reproducing

```bash
pip install -r requirements.txt            # or see environment.txt
python3 scripts/94_luad_prior_and_reference.py   # NSCLC gene-activity matrices
python3 tools/rebuild_nsclc_and_rerun.py         # equivalent standalone rebuild
python3 tools/benchmark_aggregation.py           # -> results/benchmark_*.csv
python3 tools/revision_analyses.py               # integrality, leave-one-sample-out, label sensitivity -> results/revision/
python3 tools/check_hcc_labels.py                # evidence for the two renamed HCC clusters
python3 tools/make_revision_figures.py           # earlier three-figure layout
python3 tools/make_figures_v2.py                 # current display figures (FIG_PROFILE=bmc for 170 mm)
python3 tools/report_numbers.py                  # recomputes and prints every reported quantity from the tables
# non-tumor tissues, brain and bone-marrow multiome: run order in analyses/normal_tissues/README.md
python3 analyses/independent_markers/01_independent_markers.py      # markers from independent atlases
python3 analyses/rna_sensitivity/01_rna_reference_sensitivity.py   # RNA reference variants; RNA vs ATAC
python3 analyses/real_bulk/01_real_bulk_deconvolution.py           # real bulk with flow cytometry
# survey of public datasets (download, matrices, read-outs): run order in analyses/geo_survey/REPORT.md
bash analyses/depth_calibration/run_all.sh                         # depth dependence of the gene counts
bash analyses/ga_definitions/run_all.sh                            # gene-activity definitions against RNA
python3 analyses/gwas_celltype/fetch_gwas.py                       # GWAS Catalog associations (stored copy in gwas/)
bash analyses/gwas_celltype/run_all.sh                             # blood-trait genes mapped to bone-marrow cell types
python3 tools/make_figures_v2.py 5                                 # one figure only (here Figure 5)
```

Data paths: scripts read the downloaded data under `/mnt/10t/scrna_atac/data` (path constants
at the top of each script; several also honour `$SCRNA_ATAC_BASE`). The real-tool
comparison writes intermediate files to `$REAL_TOOLS_WORK` (default
`$SCRNA_ATAC_BASE/work/real_tools`).
Random seeds are fixed in the code: 42 for the benchmark and the permutation
nulls, 0–2 for the controlled depth series.

## Notes on the analysis

- The permutation null uses the one-sided `(1 + k) / (B + 1)` estimator, so the
  smallest reportable p with B = 10,000 is 9.999 × 10⁻⁵ rather than zero (B = 2,000
  in the controlled depth series).
- Binomial thinning is applied only to the three integer count matrices. The
  distance-weighted matrices hold fractional scores (52–56 % of their non-zero
  entries are below 0.5), on which count-based operations are not defined.
- Per-cell coverage is the fragment count recorded at import (liver, colorectal)
  or the total peak count (lung), never the gene-window row sum; across the cell
  types of the three cancer-associated count matrices the two differ by
  0.82–1.16-fold because gene windows overlap.
- Uncertainty is assessed by leaving out one sample at a time, not by resampling
  cells; in the bone-marrow multiome one donor is left out at a time.
- The non-tumor tissues are aggregated one tissue at a time with the depositors'
  cell-type labels; cell types with fewer than 100 cells in a tissue are dropped.
- The survey (`analyses/geo_survey/`) follows a plan written before its data were analysed
  (`PLAN.md`); it uses the depositors' labels, and for its deposited count matrices per-cell
  coverage is the total deposited count. Analyses added after its first results are marked
  post hoc.
- The depth-dependence, gene-activity-definition and trait-gene analyses (`analyses/depth_calibration/`,
  `analyses/ga_definitions/`, `analyses/gwas_celltype/`) also follow plans fixed before they were run,
  each with its decision rule; `results/decision.txt` in each folder gives the outcome, and analyses
  run after the decision are marked post hoc.
- The bone-marrow gene-activity matrix is the one deposited by its authors. It is
  stored log-normalized, and the integer counts are recovered exactly from it
  (see `analyses/normal_tissues/README.md`).
