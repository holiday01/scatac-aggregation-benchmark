"""
02: Read-outs of the GEO survey (plan: PLAN.md, registered 2026-11-30), computed with the
    manuscript's own aggregation code (tools/benchmark_aggregation.py) and the same rules as
    the atlas analysis (analyses/normal_tissues/02_benchmark_catlas.py):

  * groups with < MIN_CELLS cells are dropped; matrices with < 3 groups are reported, not used;
  * coverage spread = max / min over groups of the median per-cell coverage;
  * top share under each strategy; inflation = raw-mean top share / CP10K-mean top share;
  * Spearman rho across groups between median coverage and share of maxima;
  * check 1: top share against 1/k, and whether the modal-argmax group is the deepest;
  * check 2 (marker panel, permutation-calibrated): only for named human labels that the atlas
    lineage rules recognize (LINEAGE / MARKERS of the atlas script); otherwise NA.

Pre-specified tests (PLAN.md): H1 one-sided Spearman between spread and inflation over the
survey matrices, and pooled with the manuscript's 63 (analyses/normal_tissues/
fig_normal_tissues_data.csv); H2 descriptive share of matrices with spread >= 2 and >= 3.

Run:  python 02_benchmark_survey.py
Out:  survey_benchmark.csv, survey_groups.csv, survey_markers.csv, survey_tests.txt
"""
import os, sys, time, re
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]                                     # repository root
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "analyses" / "normal_tissues"))
import benchmark_aggregation as B  # noqa: E402
from importlib import import_module
CAT = import_module("02_benchmark_catlas")                 # LINEAGE, MARKERS, lineage_of, top_share, strategies

DATA = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac")) / "data" / "processed" / "geo_survey"
MIN_CELLS = CAT.MIN_CELLS
SEED = 42


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def main():
    rng = np.random.default_rng(SEED)
    rows, grows, mrows = [], [], []
    for path in sorted(DATA.glob("*.h5ad")):
        name = path.stem
        a = ad.read_h5ad(path)
        species = "mouse" if a.uns["build"] == "GRCm38" else "human"
        n_by = a.obs["label"].value_counts()
        kept = n_by.index[n_by >= MIN_CELLS]
        a = a[a.obs["label"].isin(kept)].copy()
        lab = a.obs["label"].astype(str).values
        types = sorted(pd.unique(lab))
        base = dict(matrix=name, tier=a.uns["tier"], build=a.uns["build"], species=species,
                    n_cells=a.n_obs, n_types=len(types), n_samples=a.obs["sample"].nunique())
        if len(types) < 3:
            rows.append(dict(base, method="not_used", note=f"{len(types)} groups with >= {MIN_CELLS} cells"))
            log(f"{name}: {len(types)} groups, not used"); continue
        X = a.X.tocsr().astype(np.float32)
        counts = bool(np.allclose(X.data[:100000], np.rint(X.data[:100000])))
        cov = a.obs["coverage"].values.astype(float)
        med = np.array([np.median(cov[lab == t]) for t in types])
        spread = float(med.max() / med.min()); deepest = types[int(med.argmax())]
        # POST HOC (added 2026-11-30 after the Tier B read-outs, see PLAN.md): the raw mean scales
        # with the MEAN coverage of a group, which heavy-tailed coverage separates from the median
        mean_cov = np.array([cov[lab == t].mean() for t in types])
        spread_mean = float(mean_cov.max() / mean_cov.min()); deepest_mean = types[int(mean_cov.argmax())]
        if "coverage_fragments" in a.obs:
            cf = a.obs["coverage_fragments"].values.astype(float)
            mf = np.array([np.nanmedian(cf[lab == t]) for t in types]); spread_frag = float(mf.max() / mf.min())
        else:
            spread_frag = np.nan
        expressed = np.asarray(X.sum(0)).ravel() > 0
        genes = a.var_names.astype(str).values; gidx = {g: i for i, g in enumerate(genes)}
        lin = {t: (CAT.lineage_of(t) if species == "human" else None) for t in types}
        present = {l for l in lin.values() if l}
        panel = [(g, l) for l, gs in CAT.MARKERS.items() if l in present for g in gs if g in gidx]
        log(f"{name}: {a.n_obs} cells, {len(types)} groups, spread {spread:.2f}x (deepest {deepest}), "
            f"marker panel {len(panel)} genes")
        for t, m_, mc in zip(types, med, mean_cov):
            grows.append(dict(matrix=name, label=t, lineage=lin[t], n_cells=int((lab == t).sum()), median_coverage=float(m_),
                              mean_coverage_posthoc=float(mc), p99_coverage_posthoc=float(np.percentile(cov[lab == t], 99))))
        for meth, fn in CAT.strategies(X, lab, types, rng, counts):
            P = fn()
            share = CAT.top_share(P, expressed); top = int(share.argmax())
            rho, _ = spearmanr(med, share)
            if panel:
                marg = np.array([lin[types[int(P[:, gidx[g]].argmax())]] or "other" for g, _ in panel])
                mtgt = np.array([l for _, l in panel]); obs = int((marg == mtgt).sum())
                pp, nmean, _ = B.perm_p(marg, mtgt, obs, rng)
                for (g, l), ag in zip(panel, marg):
                    mrows.append(dict(matrix=name, method=meth, gene=g, target=l, argmax_lineage=ag, correct=int(ag == l)))
            else:
                obs, pp, nmean = np.nan, np.nan, np.nan
            rows.append(dict(base, method=meth, coverage_spread=spread, coverage_spread_fragments=spread_frag,
                             top_share=float(share[top]), uniform_share=1 / len(types), top_type=types[top],
                             deepest_type=deepest, top_is_deepest=bool(types[top] == deepest),
                             coverage_spread_mean_posthoc=spread_mean, deepest_by_mean_posthoc=deepest_mean,
                             top_is_deepest_by_mean_posthoc=bool(types[top] == deepest_mean),
                             rho_coverage_share=float(rho), markers_correct=obs, markers_total=len(panel),
                             perm_p=pp, null_mean=nmean, note=""))
            log(f"  {meth:15} top {types[top][:30]:>30} {share[top]:5.1%} (1/k {1/len(types):.1%}) rho={rho:+.2f}"
                + (f" markers {obs}/{len(panel)}" if panel else ""))
    R = pd.DataFrame(rows); R.to_csv(HERE / "survey_benchmark.csv", index=False)
    pd.DataFrame(grows).to_csv(HERE / "survey_groups.csv", index=False)
    pd.DataFrame(mrows).to_csv(HERE / "survey_markers.csv", index=False)

    # ---------------------------------------------------------------- pre-specified tests
    U = R[R.method.isin(["raw_mean", "cpm_mean"])].pivot_table(index=["matrix", "coverage_spread"], columns="method",
                                                               values="top_share").reset_index()
    U["inflation"] = U.raw_mean / U.cpm_mean
    old = pd.read_csv(ROOT / "analyses" / "normal_tissues" / "fig_normal_tissues_data.csv")
    lines = [f"survey matrices used: {len(U)}"]
    if len(U) >= 3:
        r1, p1 = spearmanr(U.coverage_spread, U.inflation, alternative="greater")
        both = np.r_[U.coverage_spread, old.spread], np.r_[U.inflation, old.ratio]
        r2, p2 = spearmanr(*both, alternative="greater")
        lines += [f"H1 survey: Spearman rho {r1:+.3f}, one-sided p {p1:.4g} (n = {len(U)})",
                  f"H1 pooled with the manuscript's {len(old)}: rho {r2:+.3f}, one-sided p {p2:.4g} (n = {len(U) + len(old)})"]
    for thr in (2, 3):
        k = U.coverage_spread >= thr
        lines.append(f"H2 spread >= {thr}: {int(k.sum())}/{len(U)} matrices; inflation median "
                     f"{U.inflation[k].median() if k.any() else float('nan'):.2f} vs {U.inflation[~k].median() if (~k).any() else float('nan'):.2f} below")
    lines.append(U.sort_values("coverage_spread").round(3).to_string(index=False))
    # ---------------------------------------------------------------- POST HOC (not pre-registered; PLAN.md)
    Q = R[R.method == "raw_mean"].set_index("matrix")
    U = U.set_index("matrix").join(Q[["coverage_spread_mean_posthoc", "top_is_deepest", "top_is_deepest_by_mean_posthoc"]])
    rm, pm = spearmanr(U.coverage_spread_mean_posthoc, U.inflation, alternative="greater")
    lines += ["", "POST HOC (added after the Tier B read-outs; not part of the registered tests):",
              f"raw-mean modal type = highest median-coverage group in {int(U.top_is_deepest.sum())}/{len(U)}, "
              f"= highest mean-coverage group in {int(U.top_is_deepest_by_mean_posthoc.sum())}/{len(U)}",
              f"Spearman spread (group means) vs inflation: rho {rm:+.3f}, one-sided p {pm:.4g} (n = {len(U)})"]
    (HERE / "survey_tests.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
