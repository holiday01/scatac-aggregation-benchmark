# Bone-marrow donors analyzed alone — report

Plan: `PLAN.md`, frozen 2026-12-11 15:53 CST (SHA-256 in `PLAN_FROZEN`) before `run.py` was run.
Run: `python analyses/donor_level/run.py` (about one minute after loading); check: `python analyses/donor_level/validate.py`.

## Primary result (decision rule of the plan): SUPPORTED

Agreement of per-gene maxima with RNA from the same nuclei, on each donor's RNA-informative genes
(905 to 1411 genes; 13 to 21 cell types with >= 20 cells of the donor; 1,592 to 18,467 cells):

| comparison | donors higher | median paired difference | 95 % bootstrap interval | range | sign p | Wilcoxon p |
|---|---|---|---|---|---|---|
| CP10K mean − raw mean | 10 / 10 | 0.227 | 0.168–0.302 | 0.081–0.308 | 0.00098 | 0.00098 |
| pooled CPM − raw mean | 10 / 10 | 0.243 | 0.162–0.306 | 0.113–0.319 | 0.00098 | 0.00098 |
| CP10K mean − log-normalized mean (secondary) | 8 / 10 | 0.040 | 0.001–0.050 | −0.029–0.052 | 0.055 | 0.0098 |
| coverage-matched control − raw mean (secondary) | 10 / 10 | 0.206 | 0.148–0.263 | 0.075–0.289 | 0.00098 | 0.00098 |

Per-donor agreement: CP10K mean 0.316–0.505, pooled CPM 0.308–0.528, raw mean 0.149–0.318
(lower than with all donors pooled, 0.536 and 0.228, as profiles from fewer cells are noisier).

## Secondary (descriptive)

- Normoblast, in the 7 donors with >= 20 normoblasts: share of maxima in the normoblast 0.099–0.168 under the CP10K
  mean and 0.069–0.184 under pooled CPM, against 0.026–0.097 in the RNA reference; ATAC above RNA in 7 of 7 under both.
  The normoblast was the modal type under the CP10K mean in 6 of these 7 donors.
- Three effects, share of expressed genes whose maximum changes type (median, range over donors):
  scaling (raw mean -> pooled CPM) 0.698 (0.555–0.762); weighting (pooled CPM -> CP10K mean) 0.367 (0.299–0.449);
  non-linear (CP10K mean -> log-normalized mean) 0.340 (0.267–0.528). Agreement with RNA differed between pooled CPM
  and the CP10K mean by −0.009 to +0.032.
- Top share per donor: raw mean 0.211–0.701, CP10K mean 0.103–0.168.

## Independent reproduction

`validate.py` recomputes the raw mean, CP10K mean and pooled CPM with an indicator-matrix product in float64, without
importing `tools/benchmark_aggregation.py`. All donors together reproduce `normal_tissues/bmmc_benchmark.csv`
(0.2278, 0.5362, 0.5374) and each donor reproduces `donor_level.csv`: 33 of 33 values within 0.0014 (float32 against
float64 near ties).

Files: `donor_level.csv` (donor × strategy), `donor_summary.csv` (paired comparisons), `donor_effects.csv`,
`decision.txt`, `run.log`, `validate.log`.
