# Data

No data files are stored in this repository, except the table of GWAS Catalog associations used
for the trait-gene mapping (`analyses/gwas_celltype/gwas/`, 1.7 MB). Everything analysed is public.

| accession | files used |
|---|---|
| [GSE227265](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227265) | fragment files (13 hepatocellular tumours); the deposited gene-activity matrix is used only to build the deliberately mislabelled negative control |
| [GSE201336](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201336) | fragment files for GSM6058771 (carcinoma), GSM6058772, GSM6058775, GSM6058785 (polyps), GSM6058774, GSM6058779 (unaffected mucosa); one donor with familial adenomatous polyposis, specimen types as annotated in GEO |
| [GSE270148](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270148) | filtered peak-by-cell matrices, GSM8069376–GSM8069384 |
| 10x Genomics `pbmc_granulocyte_sorted_10k` | `filtered_feature_bc_matrix.h5` and `atac_fragments.tsv.gz` (+ index) |
| [GSE184462](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184462) | the 72 per-sample `*_fragments.bed.gz` files and `GSE184462_metadata.tsv.gz` (adult cells only); file sizes were checked against the GEO file list |
| 10x Genomics `human_brain_3k` | `filtered_feature_bc_matrix.h5` and `atac_fragments.tsv.gz` (+ index) |
| [GSE194122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122) | `GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad.gz` (RNA counts, deposited ATAC gene activity, cell annotations) |
| [GSE129785](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129785) (survey) | `GSE129785_scATAC-Hematopoiesis-All.cell_barcodes.txt.gz` and the fragment files of the twelve hematopoiesis samples GSM3722015, GSM3722026-GSM3722033, GSM3722036-GSM3722038 |
| [GSE140203](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140203) (survey) | `GSM4156597_skin.late.anagen.atac.fragments.bed.gz` and `GSM4156597_skin_celltype.txt.gz` (mouse skin, SHARE-seq) |
| [GSE162170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162170) (survey) | scATAC-seq and Multiome ATAC peak counts, consensus peaks, cell metadata and Multiome cluster names |
| [GSE165837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165837) (survey) | `GSE165837_CARE_ATAC_merged_*` matrix, features, barcodes and UMAP cluster labels |
| [GSE149683](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149683) (survey) | Seurat objects GSM4508929 (cerebellum), GSM4508938 (pancreas), GSM4508940 (spleen), GSM4508941 (stomach) and the metadata of cells after doublet filtering |
| GENCODE vM25, v38lift37 (survey) | mouse annotation and GRCh37 mapping of release 38 |
| [Zenodo 10.5281/zenodo.12571947](https://doi.org/10.5281/zenodo.12571947) (CC BY 4.0) | `PBMC_counts.txt` and `PBMC_cell_fractions.txt` (EPIC-ATAC PBMC bulk ATAC-seq with flow cytometry), into `data/raw/epic_atac_pbmc_bulk/` |
| [GWAS Catalog](https://www.ebi.ac.uk/gwas/) (trait-gene mapping) | associations of GCST90002379–GCST90002407 (29 blood-cell traits, UK Biobank) and GCST90245843 (height), REST API v2, retrieved 2026-12-03; stored as `analyses/gwas_celltype/gwas/associations.tsv` (see `SOURCE.md` there) |
| CellTypist models (celltypist 1.7.1) | Immune_All_Low, Adult_Human_PrefrontalCortex, Healthy_Human_Liver, Human_Colorectal_Cancer, Human_Lung_Atlas |

Scripts resolve paths from `$SCRNA_ATAC_BASE` (default `/mnt/10t/scrna_atac`).

## Verified checksums, GSE270148 peak matrices

Re-downloaded from GEO on 2026-08-27 and compared with the working copies. Eight
files were byte-identical; `GSM8069383` was not, and the working copy was
replaced (see `../CHANGELOG.md`).

| sample | patient | bytes | MD5 |
|---|---|---|---|
| GSM8069376 | Lu881 | 42,702,046 | 8d51b78d78a628209859e52c05b5ec8d |
| GSM8069377 | Lu883 | 4,359,847 | ae5d923a3e87a8329b1b1bdca5d9b399 |
| GSM8069378 | Lu885 | 81,758,220 | 53458fecffb73e059eb3dc5049952385 |
| GSM8069379 | Lu898 | 40,101,985 | f4dbb2bb5984c73c284e67a422183387 |
| GSM8069380 | Lu912 | 89,096,964 | c582ba09d00e9c00de0c1196a5e2a56f |
| GSM8069381 | Lu929 | 23,367,057 | 6bb23b324a37c541b10366ae6faa3d0e |
| GSM8069382 | Lu931 | 31,338,664 | 861275f5e56dafbe5cae4687eca0fba3 |
| GSM8069383 | Lu934 | 36,768,155 | 826ccbbc53226c88a6469e17a2a2e6ff |
| GSM8069384 | Lu936 | 77,342,602 | 261836bc60ca46d797e995b2dfb242c4 |
