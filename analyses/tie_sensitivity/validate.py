#!/usr/bin/env python3
"""Check that the first-type top shares of analyses/tie_sensitivity reproduce the article's tables,
then summarize the tie results by family and strategy. Run from the repository root."""
import numpy as np, pandas as pd
from pathlib import Path

ROOT = Path(".")
T = pd.read_csv(ROOT / "analyses/tie_sensitivity/tie_sensitivity.csv")
RAND = {"depth_matched", "coverage_matched"}
bad = 0


def cmp(fam, key, art):
    global bad
    sub = T[T.family == fam].copy()
    sub["key"] = key(sub)
    m = sub.merge(art, on=["key", "method"], how="left", suffixes=("", "_art"))
    miss = m.top_share.isna().sum()
    det = m[~m.method.isin(RAND)]
    rnd = m[m.method.isin(RAND)]
    d_det = (det.top_first - det.top_share).abs().max()
    d_rnd = (rnd.top_first - rnd.top_share).abs().max() if len(rnd) else 0.0
    ok = miss == 0 and d_det <= 1e-9 and d_rnd <= 0.02
    bad += not ok
    print(f"{fam:7s} rows {len(m):3d}  unmatched {miss}  max |diff| deterministic {d_det:.2e}  random {d_rnd:.4f}  {'ok' if ok else 'FAIL'}")


A = pd.read_csv(ROOT / "results/benchmark_aggregation.csv")
A["key"] = A.cohort + "/" + A.model
cmp("cancer", lambda s: s.matrix, A[["key", "method", "top_share"]])
N = pd.read_csv(ROOT / "analyses/normal_tissues/catlas_benchmark.csv")
N["key"] = N.organ + "/" + N.model
cmp("atlas", lambda s: s.matrix, N[["key", "method", "top_share"]])
M = pd.read_csv(ROOT / "analyses/normal_tissues/bmmc_benchmark.csv")
M["key"] = "bone_marrow"
cmp("bmmc", lambda s: s.matrix, M[["key", "method", "top_share"]])
bm = T[T.family == "bmmc"].merge(M[["method", "argmax_agree_informative"]], on="method")
d = (bm.rna_agree_first - bm.argmax_agree_informative).abs()
d_det = d[~bm.method.isin(RAND)].max()
print(f"bmmc RNA agreement (informative genes): max |diff| deterministic {d_det:.2e}  {'ok' if d_det <= 1e-9 else 'FAIL'}")
bad += d_det > 1e-9
S = pd.read_csv(ROOT / "analyses/geo_survey/survey_benchmark.csv")
S = S[S.method != "not_used"].rename(columns={"matrix": "key"})
S["method"] = S.method.replace({"depth_matched": "coverage_matched"})   # same control, named as in aggregation_checks.py
cmp("survey", lambda s: s.matrix, S[["key", "method", "top_share"]])

print()
T["main"] = ~T.method.isin(RAND)
for lab, s in (("five aggregation strategies (and deposited mean)", T[T.main]), ("coverage-matched control", T[~T.main])):
    print(f"{lab}: {len(s)} matrix-strategy pairs over {s.matrix.nunique()} matrices; tied genes max {s.frac_tied.max():.4%} "
          f"(median {s.frac_tied.median():.4%}); |fractional - first| max {s.d_fractional.abs().max() * 100:.3f} points; "
          f"|untied - first| max {s.d_untied.abs().max() * 100:.3f} points; modal type changes {int(s.modal_changes.sum())}")
print(T[T.main].groupby("method").agg(pairs=("matrix", "size"), max_tied=("frac_tied", "max"),
                                       max_d_frac=("d_fractional", lambda x: x.abs().max() * 100),
                                       max_d_untied=("d_untied", lambda x: x.abs().max() * 100)).round(4).to_string())
bm = T[T.family == "bmmc"][["method", "n_informative", "n_informative_tied", "rna_agree_first", "rna_agree_fractional"]]
print(bm.to_string(index=False))
print("\nreproduction", "FAILED" if bad else "ok")
