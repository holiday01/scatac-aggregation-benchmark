# GEO survey of public scATAC-seq / multiome datasets — pre-registered plan (2026-11-30)

Written before any survey data were downloaded or analysed. Dataset choices, metrics and
tests below are fixed; every dataset that passes the inclusion rules is reported, whatever
its result. Changes after this date are listed at the end with the reason.

## Question

The manuscript shows, in 63 matrices from its own datasets, that the raw-mean inflation of
the top share (raw top share / CP10K top share) follows the coverage spread between cell
types (Spearman +0.54). Reviewers called normalization "routine". The survey asks two things
the manuscript cannot answer from its own data:

1. **Prevalence** — in public datasets from other laboratories, protocols and species, how
   large is the coverage spread between the authors' own cell types?
2. **Generality** — does the inflation follow the spread in those independent datasets too?

## Inclusion rules

- Public on GEO; human or mouse; not already used in the manuscript (GSE227265, GSE201336,
  GSE270148, GSE184462, GSE194122, 10x pbmc_granulocyte_sorted_10k, human_brain_3k).
- Cell-type or cluster labels deposited by the authors (names not required: the read-outs
  need only a grouping). Labels are used as given; no relabelling.
- At least 3 labelled groups with >= 100 cells each (MIN_CELLS of the manuscript).
- Download per dataset <= ~10 GB; if more samples exist, the first samples in GSM order are
  taken until the limit (rule fixed here, not chosen by result).

## Two input tiers

- **Tier A (fragments + labels)**: gene-activity matrix built exactly as in the manuscript
  (`snapatac2.pp.make_gene_matrix`, gene body + 2 kb upstream; GENCODE v38 for human,
  GENCODE vM25 for mouse); per-cell coverage = `n_fragment` at import.
- **Tier B (deposited count matrix + labels)**: deposited peak or window counts summed over
  the same gene windows; per-cell coverage = total deposited counts of the cell. Reported
  separately, because coverage here is a count total, not a fragment count.

## Read-outs per matrix (code of `tools/benchmark_aggregation.py`, unchanged)

- coverage spread = max / min over groups of the median per-cell coverage;
- top share under raw mean, log-normalized mean and CP10K mean; inflation = raw / CP10K;
- Spearman rho across groups between median coverage and share of maxima (raw mean);
- check 1 of the manuscript (top share of the modal-argmax group against 1/k and against that
  group's coverage) for every matrix; check 2 (fixed marker panel calibrated by permutation)
  only where the labels are named cell types for which the manuscript's panels apply.

## Pre-specified analyses

- H1 (generality): Spearman correlation between spread and inflation over the new matrices
  is positive (one-sided test, alpha 0.05); also reported pooled with the manuscript's 63.
- H2 (prevalence, descriptive): share of new datasets with spread >= 2 and >= 3 fold, and
  the inflation in each band.
- No dataset is excluded after its result is seen; failures to build are reported with the
  reason.

## Candidate datasets (sizes from the GEO file lists, read 2026-11-30)

| Id | Series | Data | Tier | Labels | Download |
|---|---|---|---|---|---|
| A1 | GSE129785 Satpathy 2019 | 10x scATAC, human hematopoiesis (BM, PBMC, CD34) and basal cell carcinoma T cells | A | `*cell_barcodes.txt.gz` (clusters), in GEO | 2 label files 4.6 MB + fragments of the matching samples, capped ~10 GB |
| A2 | GSE140203 Ma 2020 | SHARE-seq, mouse skin | A | `GSM4156597_skin_celltype.txt.gz`, in GEO | 5.4 GB fragments + 0.3 MB |
| B1 | GSE162170 Trevino 2021 | 10x scATAC and multiome, human fetal cortex | B | `*cell_metadata.txt.gz`, in GEO | ~0.9 GB (peak counts, peaks, metadata) |
| B2 | GSE165837 Hocker 2021 | snATAC, human adult heart | B | `*umap_cluster_labels.tsv.gz`, in GEO | ~0.5 GB (merged matrix, features, barcodes, labels) |
| B3 | GSE149683 Domcke 2020 | sci-ATAC-seq3, human fetal tissues | B | `*Metadata_of_high_quality_cells*`, in GEO | metadata 46 MB + tissue Seurat objects < 1 GB each (cerebellum, spleen, stomach, pancreas; ~0.9 GB) |
| A3 | GSE173682 Regner 2021 | 10x scATAC, gynecologic cancers | A | not in GEO listing — verify | ~16 GB (cap ~10 GB) |
| A4 | GSE139369 Granja 2019 | 10x scATAC, hematopoiesis and MPAL | A | outside GEO (authors' object) — verify | ~1 GB per sample (cap ~10 GB) |
| B4 | GSE111586 Cusanovich 2018 | sci-ATAC-seq, mouse tissues | B | outside GEO (atlas site) — verify | ~2.5 GB window matrices |

A2 also needs the GENCODE vM25 mouse annotation (`gencode.vM25.annotation.gtf.gz`, ~25 MB from
the GENCODE FTP); no mouse GTF is on lab_home.

Core set = A1, A2, B1, B2, B3 (labels confirmed in GEO; ~18 GB). A3, A4, B4 only if their
labels can be confirmed from a public source; otherwise reported as not included and why.

## What changes in the manuscript

- New Results subsection (prevalence and generality), one figure (spread vs inflation, new
  datasets marked by protocol and species), Methods subsection, Data availability entries,
  `[dataset]` references, verify_claims checks, abstract and highlights sentences within the
  250-word / 85-character limits.

## Changes after registration

All made while reading file formats, before any read-out was computed.

- 2026-11-30, A1: the GSM-order rule with the ~10 GB cap, applied to the labelled samples,
  stops after the twelve hematopoiesis files (7.0 GB); the basal cell carcinoma (TME) samples
  come later in GSM order and are therefore not included. Not a change of rule; recorded
  because the table above described A1 as including the TME set.
- 2026-11-30, A1: a hg19 annotation (GENCODE v38lift37) was added, since the deposited
  fragments may be on GRCh37; the build is chosen by TSS share as specified for every input.
- 2026-11-30, B1b (multiome): labels are the authors' RNA-modality clusters ("Multiome RNA"),
  the grouping deposited for these cells.
- 2026-11-30, B3: the deposited Seurat objects (v3.0.1) hold integer gene-level ATAC counts
  (34 051 GENCODE genes), not peak counts; they are used as deposited, without the
  peak-to-gene step. Coverage stays the total deposited counts per cell, as specified.
- 2026-11-30, A2 (input reading, no change of rule): the first build imported no cells because
  the fragment file writes the barcodes with commas (`R1.52,R2.48,R3.53,P1.05`) and the label
  file with dots (`R1.52.R2.48.R3.53.P1.05`). The whitelist is converted to the comma form and
  mapped back to the labels; 34 771 of the 34 774 labelled barcodes occur in the first 3 million
  fragments. Fixed before any A2 or A1 read-out existed (A1 had not been built, since it runs
  after A2).
- 2026-11-30, A1 (record only): chromosome sizes for GRCh37 come from `snap.genome.hg19`, which
  has no built-in sizes and therefore downloaded the UCSC hg19 FASTA (949 MB) into
  `~/.cache/snapatac2` at the first build; GRCh38 and GRCm38 sizes are built in.

## Post hoc analyses (added 2026-11-30 after the Tier B read-outs were seen)

Reported as post hoc and kept apart from H1/H2, which are unchanged.

- Observation that prompted them: in the sci-ATAC-seq3 matrices (B3) the raw mean put 64–98 %
  of maxima in one group at median spreads of only 1.2–1.5 fold, and that group was not the
  one with the highest median coverage. Coverage there is heavy-tailed (e.g. pancreas
  "Pancreas_Unknown.1": median 2 032, mean 74 968, 99th percentile 1.5 million).
- Added read-outs: spread computed on group means; whether the raw-mean modal group is the
  group with the highest mean coverage; Spearman correlation of the mean-based spread with the
  inflation. Rationale: the raw mean of a group is proportional to its mean coverage, not its
  median (manuscript Eq. 1 with the detection-rate term).
- Per-group median, mean and 99th percentile of coverage, also for the depositors' own per-cell
  fragment counts where deposited: `03_posthoc_tails.py` -> `survey_tails_posthoc.csv`; group mean
  and 99th percentile also in `survey_groups.csv`.

## Result (2026-11-30, all nine matrices; manuscript Section "Public datasets from other laboratories")

- H1 not met: Spearman rho +0.18, one-sided p 0.32 (n = 9); pooled with the 63, rho +0.50 (descriptive).
- H2: spread >= 2-fold in 7/9, >= 3-fold in 6/9; median inflation 3.31 at >= 3-fold, 2.39 below.
- Raw-mean top share above CP10K and above the coverage-matched control in 9/9 (ratio 1.31-5.55).
- Post hoc: raw-mean modal group = highest-mean group in 7/9, highest-median group in 2/9; mean/median
  within a group up to 36.9 in sci-ATAC-seq3 (fragments 37.5), at most 1.7 elsewhere.
