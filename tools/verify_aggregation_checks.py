"""
Check that tools/aggregation_checks.py reproduces the article's tables:
  * the six cancer-associated matrices and the negative control (results/benchmark_aggregation.csv):
    top share and modal type per aggregation, held-out markers in their lineage;
  * the nine survey matrices (geo_survey/survey_benchmark.csv): top share, modal type, its rank in
    median and mean coverage, Spearman rho between median coverage and share.
Deterministic quantities must agree exactly; the permutation p and the coverage-matched control,
which draw random numbers in a different order here, must agree closely.

Run:  python tools/verify_aggregation_checks.py
"""
import sys, math
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import aggregation_checks as AC          # noqa: E402
import benchmark_aggregation as B        # noqa: E402

SURVEY = next(p for p in (ROOT / "analyses" / "geo_survey", ROOT / "journal_version" / "geo_survey") if p.exists())
SDATA = B.BASE / "data" / "processed" / "geo_survey"
DET = ["raw_mean", "lognorm_mean", "cpm_mean", "pseudobulk_cpm"]
ok = fail = 0


def check(desc, cond, extra=""):
    global ok, fail
    print(f"  [{'ok ' if cond else 'FAIL'}] {desc} {extra}")
    ok, fail = ok + bool(cond), fail + (not cond)


print("Cancer-associated matrices and negative control (results/benchmark_aggregation.csv)")
R = pd.read_csv(ROOT / "results" / "benchmark_aggregation.csv").set_index(["cohort", "model", "method"])
for cohort, model, rel, labcol in B.MATRICES:
    a = ad.read_h5ad(B.BASE / rel)
    lab = a.obs[labcol].astype(str).values
    keep = ~pd.isna(a.obs[labcol].values) & (lab != "nan")
    a = a[keep].copy(); lab = a.obs[labcol].astype(str).values
    if cohort == "HCC":   # same relabelling as benchmark_aggregation.py (see the comment there)
        lab = np.where(lab == "B_cell", "Endothelial_stromal", np.where(lab == "DC", "B_cell", lab))
    X = a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)
    types = set(lab)
    panel = {g: t for g, t in B.PANEL[cohort].items() if g in set(a.var_names.astype(str)) and t in types}
    rep = AC.run_checks(X, lab, genes=a.var_names.astype(str).values, markers=panel,
                        coverage=B.true_depth(cohort, a.obs_names.values), methods=DET + ["coverage_matched"])
    T = rep.table.set_index("method")
    for m in DET:
        r = R.loc[(cohort, model, m)]
        check(f"{cohort}/{model} {m}: top share, modal type, markers",
              math.isclose(T.loc[m, "top_share"], r.top_share, rel_tol=0, abs_tol=1e-12) and T.loc[m, "top_type"] == r.top_type
              and int(T.loc[m, "markers_correct"]) == int(r.markers_correct) and int(T.loc[m, "markers_total"]) == int(r.markers_total),
              f"({T.loc[m, 'top_share']:.4f} {T.loc[m, 'top_type']} {int(T.loc[m, 'markers_correct'])}/{int(T.loc[m, 'markers_total'])}"
              f" | article {r.top_share:.4f} {r.top_type} {int(r.markers_correct)}/{int(r.markers_total)})")
        p_art, p_new = float(r.perm_p), float(T.loc[m, "perm_p"])
        close = abs(p_new - p_art) <= max(0.01, 4 * math.sqrt(max(p_art, 1e-4) * (1 - p_art) / 10_000))
        check(f"{cohort}/{model} {m}: permutation p close", close, f"({p_new:.4g} vs {p_art:.4g})")
        check(f"{cohort}/{model} {m}: modal type is the highest-median-coverage type, as in the article",
              (T.loc[m, "top_rank_by_median"] == 1) == (r.top_type == r.deepest_type))
    if "coverage_matched" in T.index:
        r = R.loc[(cohort, model, "depth_matched")]
        check(f"{cohort}/{model} coverage-matched: top share within 0.02", abs(T.loc["coverage_matched", "top_share"] - r.top_share) <= 0.02,
              f"({T.loc['coverage_matched', 'top_share']:.4f} vs {r.top_share:.4f})")
    else:
        check(f"{cohort}/{model}: coverage-matched control skipped for a non-integer matrix", not AC._is_counts(AC._as_csr(X)))

print("\nSurvey matrices (survey_benchmark.csv)")
S = pd.read_csv(SURVEY / "survey_benchmark.csv"); S = S[S.method != "not_used"].set_index(["matrix", "method"])
for path in sorted(SDATA.glob("*.h5ad")):
    a = ad.read_h5ad(path)
    rep = AC.run_checks(a.X, a.obs["label"].values, coverage=a.obs["coverage"].values, min_cells=100,
                        methods=DET + ["coverage_matched"])
    T = rep.table.set_index("method")
    for m in DET:
        r = S.loc[(path.stem, m)]
        check(f"{path.stem} {m}: top share, modal type, rank by median and mean, rho",
              math.isclose(T.loc[m, "top_share"], r.top_share, rel_tol=0, abs_tol=1e-12) and T.loc[m, "top_type"] == r.top_type
              and (T.loc[m, "top_rank_by_median"] == 1) == bool(r.top_is_deepest)
              and (T.loc[m, "top_rank_by_mean"] == 1) == bool(r.top_is_deepest_by_mean_posthoc)
              and math.isclose(T.loc[m, "rho_median_coverage_share"], r.rho_coverage_share, abs_tol=1e-9))
    check(f"{path.stem}: coverage spread on medians and means",
          math.isclose(rep.info["spread_median"], S.loc[(path.stem, "raw_mean"), "coverage_spread"], rel_tol=1e-9)
          and math.isclose(rep.info["spread_mean"], S.loc[(path.stem, "raw_mean"), "coverage_spread_mean_posthoc"], rel_tol=1e-9))
    r = S.loc[(path.stem, "depth_matched")]
    check(f"{path.stem} coverage-matched: top share within 0.02", abs(T.loc["coverage_matched", "top_share"] - r.top_share) <= 0.02,
          f"({T.loc['coverage_matched', 'top_share']:.4f} vs {r.top_share:.4f})")

print(f"\n{ok} checks passed, {fail} failed")
sys.exit(1 if fail else 0)
