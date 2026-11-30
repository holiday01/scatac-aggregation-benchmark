# Survey of public scATAC-seq and multiome datasets

**Question.** Is the coverage spread between cell types, and the excess of the raw mean over the
CP10K mean in the share of per-gene maxima, found in public data from other laboratories,
protocols and species, and does the excess follow the spread there as well?

**Plan.** `PLAN.md` was written on 2026-11-30 before any survey data were downloaded: inclusion
rules, candidate series, the two input tiers, the read-outs and the pre-specified tests (H1, H2).
Changes made afterwards while reading the file formats, and the analyses added after the first
results were seen, are listed there with their dates. The plan was not deposited elsewhere before
the analysis; its date rests on this record.

## Matrices

9 matrices from 5 series, 204,328 cells; groups are the depositors' labels with at
least 100 cells. Coverage spread is max / min over groups of the median per-cell coverage; ratio
is the raw-mean top share divided by the CP10K-mean top share.

| matrix | series | protocol | species | tissue | input | cells | groups | coverage spread | top share raw / CP10K | ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| `B3_GSE149683_fetal_spleen` | GSE149683 | sci-ATAC-seq3 | human | fetal spleen | deposited gene counts | 2,157 | 4 | 1.24 | 64.1 % / 26.9 % | 2.39 |
| `B3_GSE149683_fetal_cerebellum` | GSE149683 | sci-ATAC-seq3 | human | fetal cerebellum | deposited gene counts | 3,313 | 4 | 1.53 | 94.4 % / 27.0 % | 3.50 |
| `A2_GSE140203_mouse_skin` | GSE140203 | SHARE-seq | mouse | skin (GSM4156597) | fragments | 34,774 | 23 | 2.06 | 15.2 % / 9.5 % | 1.60 |
| `B3_GSE149683_fetal_pancreas` | GSE149683 | sci-ATAC-seq3 | human | fetal pancreas | deposited gene counts | 4,994 | 7 | 3.76 | 97.3 % / 18.2 % | 5.36 |
| `B1b_GSE162170_fetal_cortex_multiome` | GSE162170 | 10x Multiome (ATAC) | human | fetal cortex, RNA-derived clusters | deposited peak counts | 8,900 | 12 | 4.02 | 62.3 % / 15.0 % | 4.16 |
| `B2_GSE165837_adult_heart` | GSE165837 | snATAC-seq | human | adult heart | deposited peak counts | 79,515 | 9 | 4.47 | 43.5 % / 18.1 % | 2.41 |
| `B1a_GSE162170_fetal_cortex_scATAC` | GSE162170 | 10x scATAC-seq | human | fetal cortex | deposited peak counts | 31,304 | 22 | 4.98 | 22.5 % / 17.1 % | 1.31 |
| `B3_GSE149683_fetal_stomach` | GSE149683 | sci-ATAC-seq3 | human | fetal stomach | deposited gene counts | 3,840 | 7 | 5.02 | 97.8 % / 17.6 % | 5.55 |
| `A1_GSE129785_hematopoiesis` | GSE129785 | 10x scATAC-seq | human | hematopoiesis (12 samples) | fragments | 35,531 | 27 | 5.47 | 23.3 % / 9.4 % | 2.47 |

Input tiers: from fragments, the gene-activity matrix is built as the count matrix of the
benchmark (gene body + 2 kb upstream; GENCODE v38 or v38lift37, the build chosen by the share of
fragments near protein-coding TSSs, GENCODE vM25 for mouse) and coverage is fragments per cell.
From deposited peak counts, the counts are summed over the same gene windows; the deposited
gene-level counts of GSE149683 are used directly; coverage is then the total deposited count per
cell (`coverage_spread_fragments` gives the spread on the depositors' fragment counts where they
deposited them).

## Run order

```bash
bash analyses/geo_survey/00_download.sh          # ~15 GB, one connection at a time (NCBI refuses a second), resumable
R=${SCRNA_ATAC_BASE:-/mnt/10t/scrna_atac}/data/raw/geo_survey
for t in GSM4508929_cerebellum GSM4508938_pancreas GSM4508940_spleen GSM4508941_stomach; do
  Rscript analyses/geo_survey/03_export_seurat.R $R/GSE149683/${t}_filtered.seurat.RDS.gz $R/exported/$t
done
python3 analyses/geo_survey/01_build_survey.py A1 A2 B1 B2 B3   # -> $SCRNA_ATAC_BASE/data/processed/geo_survey/*.h5ad
python3 analyses/geo_survey/02_benchmark_survey.py              # read-outs and pre-specified tests
python3 analyses/geo_survey/03_posthoc_tails.py                 # post hoc: coverage tails
python3 tools/make_figures_v2.py 5                              # Figure 5
```

`03_export_seurat.R` (SeuratObject, Matrix) must run before `01_build_survey.py B3`; the two
`03_` scripts are otherwise independent. Package versions as in `environment.txt`.

## Outputs

- `survey_benchmark.csv`: one row per matrix and strategy (coverage spread, top share, modal-argmax
  type, Spearman rho across groups between median coverage and share of maxima); columns ending
  in `_posthoc` were added after the first results were seen.
- `survey_groups.csv`: per group, cells and median coverage (post hoc: mean and 99th percentile).
- `survey_markers.csv`: the marker read-out; empty, because the atlas rules that assign labels to
  marker lineages matched none of the survey labels (cluster numbers, abbreviations, or names in
  other forms). The rules were not changed after the fact.
- `survey_tests.txt`: H1, H2 and the post hoc correlation.
- `survey_tails_posthoc.csv`: per group, median, mean, 99th percentile and maximum coverage, for
  the coverage used and for the depositors' fragment counts.

## Results

- The raw mean gave a larger top share than the CP10K mean in 9 of 9 matrices
  (ratio 1.31-5.55, median 2.47) and than the coverage-matched control in
  9 of 9.
- Coverage spread 1.24-5.47-fold (median 4.02); at least two-fold in
  7, at least three-fold in 6 matrices (H2). Median ratio 3.31 at three-fold or more,
  2.39 below.
- **H1 was not met**: Spearman rho between spread and ratio +0.18, one-sided p 0.32 (n = 9). Pooled
  with the 63 matrices of the benchmark, rho +0.50 (descriptive; matrices of one dataset share cells).
- Post hoc: the raw-mean modal-argmax group was the group with the highest mean coverage in
  7 of 9 matrices and the one with the highest median coverage in 2. Within-group coverage
  was heavy-tailed in the sci-ATAC-seq3 matrices (largest mean / median 3.1-36.9) and not in
  the others (at most 1.7); the depositors' fragment counts show the same tail.

## Notes

- GRCh37 chromosome sizes come from snapatac2's `hg19` genome, which downloads the UCSC hg19 FASTA
  (about 0.95 GB) into `~/.cache/snapatac2` on first use; GRCh38 and GRCm38 sizes are built in.
- GSE140203 writes barcodes with commas in the fragment file (`R1.52,R2.48,R3.53,P1.05`) and with
  dots in the label file; `01_build_survey.py` converts between the two.
- The GSE149683 objects are Seurat v3 objects holding gene-level ATAC counts; `03_export_seurat.R`
  reads the counts slot directly (`GetAssayData(slot = )` is defunct in SeuratObject 5).
- GSE129785: the GSM-order rule with the ~10 GB cap keeps the twelve hematopoiesis samples; the
  basal cell carcinoma samples come later in GSM order and are not included.
