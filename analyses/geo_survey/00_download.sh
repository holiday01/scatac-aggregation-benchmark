#!/bin/bash
# GEO survey downloads (core set, plan of 2026-11-30). One connection at a time (NCBI returns
# 403 to a second concurrent request), resumable, with pauses; a .ok marker per finished file.
# Order: label, metadata and annotation files, Tier B files, then A2, then A1.
# The GRCh38 annotation (GENCODE v38) is the one used by analyses/normal_tissues.
R=${SCRNA_ATAC_BASE:-/mnt/10t/scrna_atac}/data/raw/geo_survey
mkdir -p $R/GSE129785 $R/GSE140203 $R/GSE149683 $R/GSE162170 $R/GSE165837 $R/annotation $R/exported
S=https://ftp.ncbi.nlm.nih.gov/geo/series; G=https://ftp.ncbi.nlm.nih.gov/geo/samples
LOG=$R/download.log; rm -f $R/DOWNLOAD_DONE
dl() {  # dest url
  [ -e "$1.ok" ] && return
  for i in 1 2 3 4 5 6; do
    curl -s -S -f -L -A "geo-survey/1.0" -C - -o "$1" "$2" && { touch "$1.ok"; echo "$(date +%T) ok $(stat -c %s "$1") $1" >> $LOG; sleep 5; return; }
    echo "$(date +%T) retry $i $2" >> $LOG; sleep 60
  done
  echo "$(date +%T) FAILED $2" >> $LOG
}
gsm() { echo "$G/${1:0:7}nnn/$1/suppl/$2"; }
# label, metadata and annotation files (small; fetched before the large files during the analysis)
for f in GSE129785_scATAC-Hematopoiesis-All.cell_barcodes.txt.gz; do dl $R/GSE129785/$f $S/GSE129nnn/GSE129785/suppl/$f; done
dl $R/GSE140203/GSM4156597_skin_celltype.txt.gz $(gsm GSM4156597 GSM4156597_skin_celltype.txt.gz)
for f in GSE162170_atac_cell_metadata.txt.gz GSE162170_multiome_cell_metadata.txt.gz GSE162170_multiome_cluster_names.txt.gz; do
  dl $R/GSE162170/$f $S/GSE162nnn/GSE162170/suppl/$f
done
for f in GSE165837_CARE_ATAC_merged_barcodes.txt.gz GSE165837_CARE_ATAC_merged_umap_cluster_labels.tsv.gz; do
  dl $R/GSE165837/$f $S/GSE165nnn/GSE165837/suppl/$f
done
dl $R/GSE149683/GSE149683_Metadata_of_high_quality_cells_after_doublet_filtering.txt.gz \
   $S/GSE149nnn/GSE149683/suppl/GSE149683_Metadata_of_high_quality_cells_after_doublet_filtering.txt.gz
dl $R/annotation/gencode.vM25.annotation.gtf.gz \
   https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz
dl $R/annotation/gencode.v38lift37.annotation.gtf.gz \
   https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh37_mapping/gencode.v38lift37.annotation.gtf.gz
# B1 GSE162170
for f in GSE162170_atac_consensus_peaks.bed.gz GSE162170_multiome_atac_consensus_peaks.txt.gz GSE162170_multiome_atac_counts.tsv.gz GSE162170_atac_counts.tsv.gz; do
  dl $R/GSE162170/$f $S/GSE162nnn/GSE162170/suppl/$f
done
# B2 GSE165837
for f in GSE165837_CARE_ATAC_merged_features.txt.gz GSE165837_CARE_ATAC_merged_matrix.mtx.gz; do
  dl $R/GSE165837/$f $S/GSE165nnn/GSE165837/suppl/$f
done
# B3 GSE149683, tissue objects < 1 GB
for f in GSM4508940_spleen GSM4508929_cerebellum GSM4508941_stomach GSM4508938_pancreas; do
  dl $R/GSE149683/${f}_filtered.seurat.RDS.gz $(gsm ${f%%_*} ${f}_filtered.seurat.RDS.gz)
done
# A2 GSE140203 SHARE-seq mouse skin
dl $R/GSE140203/GSM4156597_skin.late.anagen.atac.fragments.bed.gz $(gsm GSM4156597 GSM4156597_skin.late.anagen.atac.fragments.bed.gz)
# A1 GSE129785, hematopoiesis labels; labelled samples in GSM order while the total stays <= 10 GB
for f in GSM3722015_PBMC_Rep1 GSM3722026_Dendritic_Cells GSM3722027_Monocytes GSM3722028_B_Cells \
         GSM3722029_CD34_Progenitors_Rep1 GSM3722030_Regulatory_T_Cells GSM3722031_Naive_CD4_T_Cells_Rep1 \
         GSM3722032_Memory_CD4_T_Cells_Rep1 GSM3722033_CD4_HelperT GSM3722036_NK_Cells \
         GSM3722037_Naive_CD8_T_Cells GSM3722038_Memory_CD8_T_Cells; do
  dl $R/GSE129785/${f}_fragments.tsv.gz $(gsm ${f%%_*} ${f}_fragments.tsv.gz)
done
grep -c FAILED $LOG > $R/DOWNLOAD_DONE || true
