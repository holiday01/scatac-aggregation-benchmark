# Does normalizing before averaging change which bone-marrow cell type blood-trait genes map to?

Pre-registered 2026-12-03. Frozen (hash in PLAN_FROZEN) BEFORE any GWAS association was downloaded and before
any code of this folder was run on data. Survey and atlas are SEALED and not read.

Question: a common downstream use of cell-type gene-activity profiles is to ask which cell type the genes of a
GWAS trait point to. Blood-cell traits have an expected lineage that does not come from gene activity or from RNA.
Does normalizing before averaging (CP10K mean, pooled CPM) map blood-trait genes to the expected bone-marrow types
more often than the raw mean? Does the log-normalized mean (average of logs) do worse than the CP10K mean?

## Disclosure (what was known before freezing)
- Bone marrow (GSE194122, deposited ATAC gene-activity matrix, 69,249 cells, 22 depositor-assigned types, 10 donors)
  was used in the paper and in the depth-calibration, error-decomposition and definition tests. Known: agreement of
  per-gene maxima with RNA 0.23 (raw mean), 0.49 (log-normalized mean), 0.54 (CP10K mean, pooled CPM); under CP10K
  and pooled CPM the modal-argmax type is the normoblast (15 % of maxima vs 5 % in RNA).
- Per-type median row sum of the gene-activity matrix (computed 2026-12-03 for this plan, 5.5-fold):
  Normoblast 2913 < ID2-hi myeloid prog 4215 < ILC 4418 < Naive CD20+ B 7189 < Erythroblast 7327 < CD8+ T 7409 <
  NK 7668 < CD4+ T activated 7700 < CD16+ Mono 7876 < CD4+ T naive 8455 < Transitional B 8527 < B1 B 9047 <
  CD14+ Mono 9859 < CD8+ T naive 10857 < Plasma cell 11129 < Lymph prog 12236 < cDC2 14165 < HSC 14433 <
  Proerythroblast 14566 < pDC 14805 < MK/E prog 15796 < G/M prog 15885.
  (The paper's 6.8-fold figure uses ATAC fragments.)
- The GWAS Catalog list of the 29 studies of PMID 32888494 (Vuckovic et al. 2020, UK Biobank, 408,112 individuals)
  and their association counts (16,900 in total; height GCST90245843: 230) were viewed. No gene list was viewed.
- Bone-marrow labels were assigned by the depositors and may draw on the ATAC modality.
- Identity known before running: raw mean = pooled CPM x (mean row sum of the type) / 1e6, exactly. Any analysis
  that is invariant to a per-type scale factor (within-type ranks, correlations) gives identical results for the two.
  The analyses below compare each gene across types and are not invariant.

## Data
- Matrix: deposited `obsm["ATAC_gene_activity"]`, integer counts recovered as in the error-decomposition code
  (expm1, divided by the per-cell smallest non-zero value, rounded). Row sum r over all 19,039 genes.
- Gene universe U: genes detected (non-zero) in >= 1 % of cells (17,612).
- Cells and labels: all 69,249 cells, 22 types as deposited.
- GWAS: GWAS Catalog REST API v2 (`/gwas/rest/api/v2/associations?accession_id=...`), the 29 studies of PMID
  32888494 and, as a negative control, height GCST90245843 (Yengo et al. 2022, European ancestry).
  Association filters: p_value <= 5e-8; not a multi-SNP haplotype or SNP interaction; MHC removed
  (chr6:25,000,000-34,000,000, GRCh38 locations as returned). Genes: every gene in `mapped_genes`, kept if in U.

## Lineage groups (expected types fixed here)
| group | traits (Vuckovic 2020 study names) | expected types | chance of top type in set |
|---|---|---|---|
| E erythroid | Red blood cell count, Hemoglobin, Hematocrit, Mean corpuscular volume, Mean corpuscular hemoglobin, Mean corpuscular hemoglobin concentration, Mean spheric corpuscular volume, Red cell distribution width, Reticulocyte count, Reticulocyte fraction of red cells, High light scatter reticulocyte count, High light scatter reticulocyte percentage of red cells, Immature fraction of reticulocytes, Mean reticulocyte volume | Proerythroblast, Erythroblast, Normoblast | 3/22 |
| P platelet | Platelet count, Mean platelet volume, Platelet distribution width, Plateletcrit | MK/E prog | 1/22 |
| M monocyte | Monocyte count, Monocyte percentage of white cells | CD14+ Mono, CD16+ Mono | 2/22 |
| L lymphocyte | Lymphocyte count, Lymphocyte percentage of white cells | CD4+ T activated, CD4+ T naive, CD8+ T, CD8+ T naive, NK, ILC, Naive CD20+ B, Transitional B, B1 B, Plasma cell, Lymph prog | 11/22 |
| G granulocyte | Neutrophil count, Neutrophil percentage of white cells, Eosinophil count, Eosinophil percentage of white cells, Basophil count, Basophil percentage of white cells | G/M prog | 1/22 |
White blood cell count is excluded (mixture of lineages).
Group gene set = union over its traits; PRIMARY sets drop genes that occur in more than one group (lineage-specific);
SENSITIVITY keeps shared genes.
Coverage of expected types: G (G/M prog, highest) and P (MK/E prog, 2nd highest) are groups where a pull toward
high-coverage types would favour the raw mean; M and L (mostly low-mid) are groups where it would hurt; E is mixed
(Normoblast lowest, Erythroblast low, Proerythroblast 4th highest).

## Strategies
raw mean; CP10K mean; pooled CPM; log-normalized mean (mean of log1p of CP10K); coverage-matched control (binomial
thinning of every cell to the shallowest type's median row sum, then raw mean; seed 0). The z-scaled mean is not
used (negative values; specificity undefined). Functions: `apbc2026/tools/benchmark_aggregation.py`.

## Analyses
Specificity of gene g in type t: s_t(g) = P_t(g) / sum_u P_u(g), on each strategy's profile P.
- A1 PRIMARY (specificity gene sets, background-controlled): for each type, the top 10 % of U by s_t. For each
  group, one-sided Fisher exact test of group genes (within U) against the rest of U for membership in each type's
  set; BH-FDR over the 22 types. Top type = smallest p (ties: larger odds ratio). A group is CORRECT if its top type
  is in the expected set and has FDR < 0.05. Margin = -log10 p(best expected type) - (-log10 p(best other type)),
  p floored at 1e-300.
- A2 SECONDARY ("reading a row-scaled heatmap", no background): z-score each gene's profile across the 22 types;
  score of type t = mean z over the group's genes; top type = argmax; CORRECT if in the expected set.
  Margin = score(best expected) - score(best other).
- A3 SECONDARY (per-gene maxima): odds ratio and Fisher p for group genes vs the rest of U having their argmax in an
  expected type.
- Negative controls: N1 height gene set (same filters, genes also in a blood group kept): number of types with
  FDR < 0.05 under A1; A2 top type. N2 for each group, 1000 random gene sets of the same size drawn from U within
  detection-rate deciles matched to the group (detection rate is strategy-independent; seed 0): fraction whose A2
  top type is one of the three highest-coverage types (G/M prog, MK/E prog, pDC); fraction with any A1 type at
  FDR < 0.05.
- Uncertainty: leave-one-donor-out (10 replicates): profiles recomputed without one donor; a type with < 20
  remaining cells is dropped in that replicate. A1 and A2 margins recomputed.

## Hypotheses and decision rule (written before running)
H-A (normalize before averaging improves the mapping), on A1:
- SUPPORTED if, in the full data, the number of CORRECT groups (of 5) is >= raw mean + 1 for BOTH the CP10K mean and
  pooled CPM, AND for each of them the mean margin over the 5 groups exceeds the raw mean's in >= 8 of 10
  leave-one-donor-out replicates.
- NOT SUPPORTED if the raw mean's number of CORRECT groups is >= that of both the CP10K mean and pooled CPM.
- INCONCLUSIVE otherwise.
The same rule is applied to A2 and reported as a separate, secondary verdict.
H-B (average on the linear scale, take any log afterwards): the same rule on A1 with the log-normalized mean in place
of the raw mean and the CP10K mean as the only normalized strategy; secondary.
Predictions (written before running, not part of the rule): raw-mean errors land on high-coverage types
(G/M prog, MK/E prog, pDC, Proerythroblast, HSC, cDC2); M and L are the groups most likely to change; G and P may
favour the raw mean. Because the normoblast is over-assigned under CP10K and pooled CPM, a correct E group under
those strategies may partly reflect that; the decision is also recomputed without E and reported as a sensitivity
(not decisive).
Thresholds (+1 of 5 groups, 8 of 10 replicates, top 10 %, FDR 0.05) are fixed here. Results just short of a
threshold are reported as such.

## Outcomes to report
Per strategy x group: gene-set size, top type, CORRECT, margin, FDR-significant types (A1), A2 top type and margin,
A3 odds ratio; leave-one-donor-out margins; N1 and N2; sensitivity with shared genes and without E. Contradicting
results as prominent as supporting ones. Anything added after freezing is labelled post hoc.

## Changes after freezing
(none)
