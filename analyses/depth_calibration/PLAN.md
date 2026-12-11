# Go/No-Go: depth-calibrated aggregation (H1: counts ~ depth^alpha, alpha < 1)

Frozen 2026-12-02 before any analysis code was run. Only cell counts, median depths and
row sums per type (`results/benchmark_depth_by_type.csv`, already published) were looked at
when choosing the groups below. The task text is the user's specification; every choice it
leaves open is fixed here.

## Disclosure: what had been seen before this plan
- The survey and the atlas are SEALED here: no script in this folder reads their matrices,
  labels or result tables. They are not blind, however: the paper already reports the six
  strategies on both, and the summary that motivated H1 quoted a survey value (median
  coverage/share correlation of the CP10K mean, -0.36). They can confirm a frozen estimator
  but are not untouched data for H1.
- The bone-marrow normoblast observation that motivated H1 comes from one of the three
  multiome sets. Agreement on bone marrow is therefore not independent evidence for H1.
- Dev results of raw / CP10K / pooled CPM (top share, markers) are in the paper and known.

## Data
- Dev: the three integer COUNT matrices (gene body + 2 kb): HCC
  (`atac_hcc_geneactivity_proximal.h5ad`), COAD (`coad_geneactivity_proximal.h5ad`),
  NSCLC (`luad_geneactivity_proximal.h5ad`), labels and HCC relabelling as in
  `tools/benchmark_aggregation.py`. The weighted matrices are not counts and are not used.
- Depth: HCC and COAD = total deduplicated fragments per cell (`n_fragment`); NSCLC = total
  counts of the deposited filtered peak matrix (no fragment file is deposited, so this is
  depth in peaks). Both from `benchmark_aggregation.true_depth`. The row sum of the gene
  matrix is a sensitivity depth.
- Multiome (PBMC, brain, bone marrow): RNA-agreement read-out only, count matrices, the
  depths of the paper (`n_fragment`; `ATAC_atac_fragments`). Nothing is chosen on them.

## Seeds
0-4 wherever anything is sampled (bootstrap, thinning, simulation).

## Step 1
- Eligible type: >= 500 cells and P95/P5 of depth >= 2.
- 10 depth-quantile bins per type. Group statistic: global alpha = OLS slope of
  log(mean row sum) on log(mean depth) over the bins.
- CI: percentile 95 % of 1000 bootstrap resamples of cells (200 per seed), bins rebuilt.
- Per-gene alpha: Poisson log-linear fit of bin totals (offset log n cells in bin), equivalent to
  log(mean) ~ alpha log(depth) without dropping empty bins; genes with >= 50 counts in the
  type. Report median, IQR by type, and by tertile of mean accessibility; bootstrap CI of the
  type median (100 resamples, 20 per seed).
- 1b: thinning. Cells in the top quartile of depth of each eligible type; fractions 0.1, 0.2,
  0.3, 0.5, 0.7, 1.0; 5 seeds. HCC and COAD: fragments thinned in the imported fragment
  objects and `snapatac2.pp.make_gene_matrix` re-run (same arguments as the paper's
  matrices). NSCLC has no fragments: peak counts thinned and multiplied by the peak-to-gene
  matrix of `rebuild_nsclc_and_rerun.py`. Alpha = slope of log(mean row sum) on
  log(fraction).
- Note fixed in advance: the gene count is a sum over fragments, so fragment thinning
  gives alpha = 1 in expectation whatever the biology (E[count] is proportional to the
  kept fraction). Step 1b therefore cannot test H1; it tests that counting is linear. The
  cross-cell fit 1a is what tests H1, and it is confounded by cell heterogeneity.
- 6 groups for criterion (a): the two eligible types with the most cells in each of HCC,
  COAD, NSCLC. A group passes if alpha < 0.9 and the upper 95 % bound < 1.0.
  Sensitivity: all eligible types; the lowest- and highest-depth eligible type per dataset;
  row-sum-independent depth (NSCLC only has peak depth, see above).

## Step 2
- Profiles: per-type pooled CPM of the dev count matrix (genes with >= 10 counts in that
  type's dataset), renormalised to sum 1 per type ("relative", PRIMARY). Sensitivity
  ("absolute"): profiles scaled to keep each type's own total count per unit depth^alpha
  (type-specific scale), so the truth has unequal type totals.
- Depths drawn with replacement from the observed per-type depths; min(n_type, 1000) cells
  per type; count ~ Poisson(c * p_tg * d^alpha_sim), c set so that the expected row sum at
  the dataset's median depth equals the observed median row sum.
- alpha_sim 0.6, 0.8, 1.0; 5 seeds; HCC, COAD, NSCLC. alpha_hat = Step 1a estimator on the
  simulated cells (median over eligible types, one value per dataset, all types pooled).
- Estimators: raw mean, CP10K mean, pooled CPM, calibrated (mean of count / d^alpha_hat).
- Error = fraction of genes whose argmax type differs from the truth argmax (relative truth:
  argmax of p; absolute truth: argmax of c_t p). Also Spearman(type mean depth, share).
- Criterion (b): mean error over datasets, seeds and alpha_sim in {0.6, 0.8}, relative truth:
  calibrated <= 0.8 x CP10K. Reported also: absolute truth.
- Expected in advance, stated so it cannot be presented as a surprise: with one common alpha
  the row sum is proportional to d^alpha, so CP10K and pooled CPM already remove it. A
  gain over CP10K can only come from type-total differences in the truth (absolute variant).

## Step 3
- Estimators on the dev count matrices: raw, CP10K, pooled CPM, calibrated with the
  dataset's alpha_hat = median over eligible types of the Step 1a global alpha (one scalar per
  dataset, because type-specific alphas give types different units), depth as in Step 1,
  capped mean (cells above the type's P95 depth scaled down to P95 before the raw mean).
- Markers: PANEL of `benchmark_aggregation.py` (22 + 41 + 36). Top share distribution:
  share per type. Spearman(type mean depth, share); also median depth, as in the paper.
- RNA agreement (multiome): fraction of RNA-informative genes with equal argmax, definitions
  of the paper, count matrices, alpha = pooled dev alpha_hat (median over all eligible dev
  types). The panel-free part of Step 3 for multiome: PBMC, brain, bone marrow.
- Criterion (c): mean over the 3 dev count matrices of |rho(mean depth, share)|:
  calibrated < CP10K; AND summed markers of calibrated >= 0.98 x pooled CPM. Per-dataset values
  are reported.

## Decision
GO only if (a), (b) and (c) all hold with the definitions above; otherwise NO-GO.
Sensitivities are reported beside the verdict and never change it.

## Changes after freezing
- 2026-12-02, before any real data were fitted: the row-sum sensitivity depth is dropped; with depth = row sum the global
  alpha is 1 by construction, so it cannot test anything. Figures use relative axes.
- 2026-12-02, after 04_decide.py had run and the verdict was known: 05_posthoc.py and 06_figures.py were added. Post hoc,
  descriptive; they do not enter the decision. 01-04, common.py and run_all.sh are unchanged (hashes in PLAN_FROZEN).
- 2026-12-03, correction of fact after the verdict: the Data section says no fragment file is deposited for NSCLC; that is wrong (GEO GSE270148 deposits fragments.tsv.gz for the tumor samples). The NSCLC matrix used here is the deposited peak matrix. Nothing was rerun.
