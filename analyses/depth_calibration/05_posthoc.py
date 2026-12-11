"""POST HOC, not part of the decision (written after 04_decide.py ran). Attributes the differences seen in
Step 3 to their sources and measures two confounders. DEV data only.
 A. gene-matrix row sum / depth ratio per type (fragments vs row sum as the denominator)
 B. calibrated with alpha = 1 (depth = fragments) vs calibrated with alpha_hat
 C. in the relative simulation at alpha = 1 (only sampling noise), share of genes assigned to the
    lowest-depth type: truth vs CP10K, pooled CPM, calibrated; and the truth's own rho(depth, share)"""
import importlib
from common import *
from scipy.stats import spearmanr
SIM = importlib.import_module("02_simulate")
A = pd.read_csv(RES / "step1a_alpha_by_type.csv"); EL = A[A.eligible]
ah = {c: float(EL[EL.cohort == c].alpha_global.median()) for c in COHORTS}
ra, rb, rc = [], [], []
for name in COHORTS:
    D = load_dev(name); ok = np.isfinite(D["dep"]) & (D["dep"] > 0)
    X, lab, dep, types = D["X"][ok], D["lab"][ok], D["dep"][ok], D["types"]
    rs = np.asarray(X.sum(1)).ravel(); gidx = {g: i for i, g in enumerate(D["genes"])}
    expressed = np.asarray(X.sum(0)).ravel() > 0
    panel = {g: t for g, t in D["panel"].items() if g in gidx and t in types}
    for t in types:
        m = lab == t; ra.append(dict(cohort=name, cell_type=t, rowsum_over_depth=float(rs[m].sum() / dep[m].sum()), mean_depth=float(dep[m].mean())))
    for label, a in (("calibrated_alpha_hat", ah[name]), ("calibrated_alpha_1", 1.0), ("calibrated_alpha_0.8", 0.8)):
        P = B.m_raw(scale_cells(X, dep ** -a), lab, types); sh = share_of(P, expressed)
        md = np.array([dep[lab == t].mean() for t in types])
        rb.append(dict(cohort=name, variant=label, alpha=a, top_share=float(sh.max()), rho_mean_depth=float(spearmanr(md, sh)[0]),
                       markers=int(sum(types[int(P[:, gidx[g]].argmax())] == panel[g] for g in panel)), total=len(panel)))
    P, g, _ = SIM.profiles(D); dbt = [dep[lab == t] for t in types]; nb = [min(len(d), 1000) for d in dbt]
    truth = P.argmax(0); ts = np.bincount(truth, minlength=len(types)) / truth.size
    md = np.array([d.mean() for d in dbt]); lo = int(np.argmin(md)); med_d, med_r = np.median(dep), np.median(rs)
    for s in SEEDS:
        raw, cp, pool, labs, d, r, store = SIM.simulate(P, np.full(len(types), med_r / med_d), dbt, 1.0, np.random.default_rng([s, 99]), nb)
        sh = {m: np.bincount(Q.argmax(0), minlength=len(types)) / truth.size for m, Q in (("cpm_mean", cp), ("pseudobulk_cpm", pool))}
        rc.append(dict(cohort=name, seed=s, low_type=types[lo], truth_share=float(ts[lo]), **{f"{m}_share": float(v[lo]) for m, v in sh.items()}))
        rc[-1]["truth_rho"] = float(spearmanr(md, ts)[0])
    log(f"{name} done")
    del D, X
pd.DataFrame(ra).to_csv(RES / "posthoc_rowsum_over_depth.csv", index=False)
pd.DataFrame(rb).to_csv(RES / "posthoc_calibrated_alpha.csv", index=False)
pd.DataFrame(rc).to_csv(RES / "posthoc_sim_lowdepth_share.csv", index=False)
