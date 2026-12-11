# Does the gain from linear-scale normalization hold in each bone-marrow donor analyzed alone?

Plan fixed 2026-12-11 before any code of this folder was run on data (hash in PLAN_FROZEN).

## Question
In the ten-donor bone-marrow multiome, the pooled analysis and leave-one-donor-out folds show that the CP10K mean
and pooled CPM agree with RNA from the same nuclei on more RNA-informative genes than the raw mean. Leave-one-donor-out
folds share nine of ten donors and are not independent. Does the gain appear when each donor is analyzed alone, with
profiles, RNA reference and informative genes built from that donor's cells only?

## Disclosure (what was known before fixing this plan)
- Pooled over donors (analyses/normal_tissues/bmmc_benchmark.csv): agreement on the 856 RNA-informative genes 0.23 raw
  mean, 0.22 z-scaled mean, 0.49 log-normalized mean, 0.47 deposited mean, 0.54 CP10K mean and pooled CPM, 0.53
  coverage-matched control. CP10K mean and pooled CPM put the most maxima (15 %) in the normoblast against 5 % in RNA.
- Leave-one-donor-out ranges (bmmc_lodo.csv) were known; no single-donor analysis had been run.
- Cells per donor (types with >= 100 cells overall): 1,679 to 18,467; types with >= 20 cells per donor: 13 to 21;
  normoblasts >= 20 cells in 7 donors. These counts were looked up to set the rules below; no profile was computed.

## Data and rules
- Matrix, labels, count recovery, types (>= 100 cells overall) and strategies exactly as in
  analyses/normal_tissues/06_benchmark_bmmc.py: raw mean, z-scaled mean, log-normalized mean, deposited mean,
  pooled CPM, CP10K mean, coverage-matched control (seed 42).
- For donor d: cells of d in types with >= 20 cells of d. A donor is analyzed if it has >= 5 such types.
- RNA reference for d: CP10K mean of the GEX counts of the same cells. RNA-informative genes for d: genes expressed in
  d's ATAC matrix, detected in >= 1 % of d's cells in RNA, whose RNA maximum is at least twice the second value and > 0.
- Agreement for d: share of d's RNA-informative genes whose maximum over d's types is in the same type for ATAC and RNA.
  Values are compared only within a donor (type sets differ between donors).

## Primary test (decision rule fixed here)
Normalization is supported at donor level if the CP10K mean and pooled CPM each agree with RNA on more informative
genes than the raw mean in at least 9 of 10 donors (one-sided exact sign test p = 0.011 at 9/10), and not supported if
either does so in 7 or fewer. Reported with each donor's values, the median paired difference, its 95 % percentile
bootstrap interval over donors (10,000 resamples, seed 42) and the one-sided exact Wilcoxon signed-rank p.

## Secondary (descriptive, no decision rule)
1. CP10K mean against the log-normalized mean, and the coverage-matched control against the raw mean: same statistics.
2. Normoblast, in donors with >= 20 normoblasts: share of all expressed genes' maxima in the normoblast under the CP10K
   mean and pooled CPM, against the share of the RNA reference's maxima (over shared genes) in the normoblast;
   number of donors in which ATAC exceeds RNA.
3. Three effects, as the share of expressed genes whose maximum changes type: raw mean -> pooled CPM (per-type
   scaling), pooled CPM -> CP10K mean (cell weighting), CP10K mean -> log-normalized mean (non-linear transform);
   median and range over donors.
4. Top share and modal type of each strategy per donor.

## Not done
No re-labelling, no change of thresholds after seeing results; any further analysis is labelled post hoc.
