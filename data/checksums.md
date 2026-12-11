# Checksums of the deposited input files

MD5 of every file the scripts in `scripts/` read. Verify a download against these
before re-running the pipeline. Paths are stripped to the file name; see the
accession table in [`README.md`](README.md) for where each comes from.


## GSE270148 (NSCLC)

| file | md5 |
|---|---|
| `GSM8069376_hs_scATACseq_Tumor_Lu881_filtered_peak_bc_matrix.h5` | `8d51b78d78a628209859e52c05b5ec8d` |
| `GSM8069377_hs_scATACseq_Tumor_Lu883_filtered_peak_bc_matrix.h5` | `ae5d923a3e87a8329b1b1bdca5d9b399` |
| `GSM8069378_hs_scATACseq_Tumor_Lu885_filtered_peak_bc_matrix.h5` | `53458fecffb73e059eb3dc5049952385` |
| `GSM8069379_hs_scATACseq_Tumor_Lu898_filtered_peak_bc_matrix.h5` | `f4dbb2bb5984c73c284e67a422183387` |
| `GSM8069380_hs_scATACseq_Tumor_Lu912_filtered_peak_bc_matrix.h5` | `c582ba09d00e9c00de0c1196a5e2a56f` |
| `GSM8069381_hs_scATACseq_Tumor_Lu929_filtered_peak_bc_matrix.h5` | `6bb23b324a37c541b10366ae6faa3d0e` |
| `GSM8069382_hs_scATACseq_Tumor_Lu931_filtered_peak_bc_matrix.h5` | `861275f5e56dafbe5cae4687eca0fba3` |
| `GSM8069383_hs_scATACseq_Tumor_Lu934_filtered_peak_bc_matrix.h5` | `826ccbbc53226c88a6469e17a2a2e6ff` |
| `GSM8069384_hs_scATACseq_Tumor_Lu936_filtered_peak_bc_matrix.h5` | `261836bc60ca46d797e995b2dfb242c4` |

## 10x PBMC Multiome

| file | md5 |
|---|---|
| `pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5` | `df86844b99161b9487090d91e644745e` |
| `pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz` | `7635e27373de5dabd5b54ad58a30bc61` |

## GSE201336 (COAD)

| file | md5 |
|---|---|
| `GSM6058771_A001-C-007-D_20200817_fragments.tsv.gz` | `227fe20756f743b268d9200a12069b9b` |
| `GSM6058772_A001-C-014-D_20200715_fragments.tsv.gz` | `cda19d3a1cf02b588616d730576c5058` |
| `GSM6058774_A001-C-023-D_20200715_fragments.tsv.gz` | `351b855a971474a02328468fd1b58df3` |
| `GSM6058775_A001-C-104-D_20200214_fragments.tsv.gz` | `f7d3b61ed8b23b856d936f6657b2b383` |
| `GSM6058779_A001-C-123-D_20200214_fragments.tsv.gz` | `72c0ef217d2cab08beb4929bab0cb8d3` |
| `GSM6058785_A001-C-218-D_20200214_fragments.tsv.gz` | `cce50f215cc02f95890c682aea940edf` |

## GSE227265 (HCC)

| file | md5 |
|---|---|
| `GSE227265_fragments_AllSamples.tsv.gz` | `5f864dc315738d716b413b9d364b735d` |
| `GSE227265_GeneActivity.mtx` | `0fd2d72bd49f55b3a61afcaf5518a346` |

_generated 2026-08-27T15:49:31Z_


## Zenodo 10.5281/zenodo.12571947 (EPIC-ATAC PBMC bulk), downloaded 2026-11-11

| file | bytes | md5 |
|---|---|---|
| `PBMC_counts.txt` | 4,033,355 | `30af03ce45b3bc5e983e3f9a161490f4` |
| `PBMC_cell_fractions.txt` | 1,115 | `281bf2792c81e29ec729348862ea3316` |

## GEO survey (`analyses/geo_survey/`), downloaded 2026-11-30

Files read by `analyses/geo_survey/01_build_survey.py` (directly or through `03_export_seurat.R`).

| file | md5 |
|---|---|
| `GSE129785/GSE129785_scATAC-Hematopoiesis-All.cell_barcodes.txt.gz` | `9009b092f7384f47b7424fb7f75ddee1` |
| `GSE129785/GSM3722015_PBMC_Rep1_fragments.tsv.gz` | `8b0e0504a59785dd359f6debf72925da` |
| `GSE129785/GSM3722026_Dendritic_Cells_fragments.tsv.gz` | `e194e44f5e2bc33e415b49ebb03b57e9` |
| `GSE129785/GSM3722027_Monocytes_fragments.tsv.gz` | `b9e283a2b87a251d3dbc7f00cd27bcf9` |
| `GSE129785/GSM3722028_B_Cells_fragments.tsv.gz` | `b7b77907cb5e6248144eed8aea10b5e6` |
| `GSE129785/GSM3722029_CD34_Progenitors_Rep1_fragments.tsv.gz` | `9a4d44aa4b15c39248ca71b203af5bb8` |
| `GSE129785/GSM3722030_Regulatory_T_Cells_fragments.tsv.gz` | `fbeda8a691745a8fe217fd644f5eca6a` |
| `GSE129785/GSM3722031_Naive_CD4_T_Cells_Rep1_fragments.tsv.gz` | `ebe344b156e77d63350781d6e4977f8c` |
| `GSE129785/GSM3722032_Memory_CD4_T_Cells_Rep1_fragments.tsv.gz` | `49d7208e7880dc236c066ec680f96a10` |
| `GSE129785/GSM3722033_CD4_HelperT_fragments.tsv.gz` | `84ce5b753a4019c3345523c636d04033` |
| `GSE129785/GSM3722036_NK_Cells_fragments.tsv.gz` | `b3e5559553af2fd7498cea5d03f6f520` |
| `GSE129785/GSM3722037_Naive_CD8_T_Cells_fragments.tsv.gz` | `a43659edfed7c297a36eb214e2bd727c` |
| `GSE129785/GSM3722038_Memory_CD8_T_Cells_fragments.tsv.gz` | `37fd9946a53ca3924b104dbf2af0842b` |
| `GSE140203/GSM4156597_skin.late.anagen.atac.fragments.bed.gz` | `e8cc59128fd36e7e766c185b60960aea` |
| `GSE140203/GSM4156597_skin_celltype.txt.gz` | `c58b5bc29828c7bb56aeeb853b7c2225` |
| `GSE149683/GSE149683_Metadata_of_high_quality_cells_after_doublet_filtering.txt.gz` | `bb1815f72a34f4a610e997fc7433805a` |
| `GSE149683/GSM4508929_cerebellum_filtered.seurat.RDS.gz` | `85bd3eb60868b936aaf89ff0dcb42425` |
| `GSE149683/GSM4508938_pancreas_filtered.seurat.RDS.gz` | `5f7e58ac915be0a783a40e9b0e6b353a` |
| `GSE149683/GSM4508940_spleen_filtered.seurat.RDS.gz` | `05e9be211acb2e2dc6c009f94e1d58db` |
| `GSE149683/GSM4508941_stomach_filtered.seurat.RDS.gz` | `de59c096fcda5992d0c1db3cfa6818fc` |
| `GSE162170/GSE162170_atac_cell_metadata.txt.gz` | `6a48b0accc21e86577aec8406750c963` |
| `GSE162170/GSE162170_atac_consensus_peaks.bed.gz` | `aa620eac6d5b3ca8983f0780775cadd8` |
| `GSE162170/GSE162170_atac_counts.tsv.gz` | `e03d7bad5170584ab2cc5d97c3c4bff6` |
| `GSE162170/GSE162170_multiome_atac_consensus_peaks.txt.gz` | `9481374ba303b098ed74286961fa561f` |
| `GSE162170/GSE162170_multiome_atac_counts.tsv.gz` | `c0991a4766d8f5e0c93fe69378069bbf` |
| `GSE162170/GSE162170_multiome_cell_metadata.txt.gz` | `ab2687f9c01448d07bd0411d8d20b2f4` |
| `GSE162170/GSE162170_multiome_cluster_names.txt.gz` | `07427984630409803b2ac568aaf248c3` |
| `GSE165837/GSE165837_CARE_ATAC_merged_barcodes.txt.gz` | `8516ed776dfb14626a8968c059258470` |
| `GSE165837/GSE165837_CARE_ATAC_merged_features.txt.gz` | `bfc80c1a740d0c4a81319e1ad4c6f294` |
| `GSE165837/GSE165837_CARE_ATAC_merged_matrix.mtx.gz` | `59a6c334b38550c653a7177cac321fdf` |
| `GSE165837/GSE165837_CARE_ATAC_merged_umap_cluster_labels.tsv.gz` | `eae94da048e1beb59ed386bd6ef4ea6c` |
| `annotation/gencode.v38lift37.annotation.gtf.gz` | `bacc3ea0adb725b6ad90bb62e040845f` |
| `annotation/gencode.vM25.annotation.gtf.gz` | `0c38fc4ccbc731a2708fc91e7f1c2efd` |

## GWAS Catalog associations (`analyses/gwas_celltype/`), retrieved 2026-12-03

| file | md5 |
|---|---|
| `analyses/gwas_celltype/gwas/associations.tsv` (stored in this repository) | `47f86e45c8c2343bb25ccacd880a2d2e` |
