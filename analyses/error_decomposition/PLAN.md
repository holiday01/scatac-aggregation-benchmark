# Error decomposition for scATAC cell-type profiles (diagnosis only)

Frozen 2026-12-02 before any D1-D5 analysis code was run. The task text is the user's specification
(message of 2026-12-02); everything it leaves open is fixed below. Survey and atlas are SEALED and are not read.

## Disclosure
- Known before freezing: dev/multiome values of the previous test (RNA agreement of CP10K 0.63 PBMC, 0.70 brain,
  0.54 bone marrow; markers 52/59 of 99). No threshold below was set from them.
- Survey and atlas are not blind (the paper uses them); this run does not read them.
- Labels of PBMC and brain are derived from RNA, so RNA is both reference and label source (circular in favour of RNA).

## Data and references
HCC, COAD, NSCLC: integer count matrices (gene body + 2 kb), labels as in the paper. PBMC, brain: count ("proximal")
matrices; bone marrow: deposited counts. RNA reference = CP10K mean over all cells of the RNA counts (paper's
definition), informative genes = top type >= 2x second (paper's). Depth: HCC/COAD fragments, NSCLC peak counts,
multiome fragments.

## Methods evaluated
raw mean, CP10K mean, pooled CPM. DECISION METHOD = CP10K mean; pooled CPM and raw are reported as sensitivity.

## Metrics
- RNA-consistency: fraction of informative genes whose argmax type equals the RNA argmax (multiome). Primary.
- Marker recovery: fraction of the held-out panel in its own lineage. Primary for HCC, COAD, NSCLC (panels: B.PANEL;
  PBMC 51 and brain 38 genes from the existing scripts, parsed not executed; bone marrow has no panel).
- Spearman of the ATAC and RNA per-type profiles across genes, mean over types (multiome; secondary).

## D1 learning curve
Cells per type subsampled without replacement to 10, 20, 30, 50, 70, 100 % (5 seeds, stratified, at least 10 cells per
type); profiles recomputed; RNA reference fixed to the full data. Gain of the last doubling = accuracy(100 %) minus the
mean over seeds of accuracy(50 %), per method; CI = bootstrap over genes/markers (2000, item-level paired).
VARIANCE-limited if the curve is still rising: gain > x with x = 0.01 (1 percentage point per doubling of cells) AND
CI lower bound > 0. PLATEAU if gain <= x. RNA-side ceiling reported (agreement of two random half-split RNA references
on informative genes; not in the rule).

## D2 depth stratification
Accuracy per cell type (RNA: informative genes with that RNA argmax type; markers: genes targeting that type) against
type mean depth: Spearman, and difference in mean accuracy between the lowest-depth half and highest-depth half of types
(middle type dropped when the count is odd). Accuracy per gene accessibility tercile (mean CP10K over cells).
"Low-depth types worst" = the half difference (high minus low) >= 0.05 AND bootstrap CI lower bound > 0.
Both hold for VARIANCE.

## D3 gene-activity bias (multiome)
Per gene, regress log2(RNA CP10K + 0.1) on log2(ATAC CP10K + 0.01) pooled over genes x types within the dataset
(global intercept and slope); residual e_gt. Systematic genes: sign of e_gt equal in >= 80 % of types and |mean e| > 1;
top lists written out. Pattern disagreement per informative gene D_g = 1 if the ATAC argmax differs from the RNA argmax.
Features: log10 gene length, number of peaks overlapping the gene window, log10(1 + distance TSS to nearest peak).
Explained fraction = cross-validated (5-fold, 5 seeds) McFadden R2 of a logistic regression of D_g on the 3 features;
also CV R2 of the pattern Spearman. UPSTREAM if D1 PLATEAU and explained fraction > y with y = 0.10 and its
bootstrap CI lower bound > 0. Feature coefficients and correlations of mean residuals reported.
Note fixed in advance: a gene-level mean offset (over/under-prediction) does not change the argmax across types, so the
offset list is descriptive and only the pattern disagreement enters the rule.

## D4 label noise
Flagged labels: NSCLC non-immune types (Epithelial, Endothelial, Fibroblast), as in the task. COAD: Leiden clusters
(saved in coad_atac_geneactivity_full.h5ad) whose name under per-cell CP10K scoring with the same 72-gene labelling panel
(which is disjoint from the held-out panel) differs from the assigned broad type. Markers whose target type is removed are
excluded; argmax is over remaining types.
LABEL if the marker accuracy after removing flagged labels minus before is > z, z = 0.05, and the bootstrap (markers) CI lower
bound > 0, and the gain exceeds that of 5 random removals matched in size (same number of types for NSCLC; same cells
per type for COAD). Also reported: same-marker accuracy before/after, and the share of wrong markers that target flagged types.
HCC, PBMC, brain, bone marrow: no flagged labels, LABEL not testable.

## D5 donors (bone marrow)
Per (donor, type) pooled CPM-type profile with >= 20 cells; per gene two-way additive model on log1p(CP10K) profiles:
sum-of-squares fraction for type, donor and residual (type II), median over genes. Per-donor accuracy (single-donor
profile vs the full RNA reference). Descriptive; no rule.

## Assignment
For each dataset the rules above are tested; if several hold, the dominant one has the largest ratio of its statistic
to its threshold. If none holds: "none (unresolved)". Recommendation: the algorithm family of the most frequent dominant
source over datasets where a rule fired; if fewer than half of the datasets have a fired rule, no new algorithm is
recommended. Seeds 0-4. Not testable is written where a rule cannot apply.

## Changes after freezing
- 2026-12-02, before the first run: the loader check (no accuracy computed) showed that the COAD rule flags 25 of 36 clusters
  (22,036 of 39,398 cells). The rule is kept as frozen; this is reported with the result.
- 2026-12-02, after the verdict: posthoc.py and figures.py added (post hoc, not part of the rules). 01-code (edlib, decompose, decide) unchanged.
