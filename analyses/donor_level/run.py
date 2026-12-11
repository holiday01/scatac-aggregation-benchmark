#!/usr/bin/env python3
"""
Single-donor analysis of the ten-donor bone-marrow multiome (plan: PLAN.md, frozen in PLAN_FROZEN).

For each donor analyzed alone: profiles under the seven strategies of analyses/normal_tissues/06_benchmark_bmmc.py,
an RNA reference and RNA-informative genes from the same cells, agreement of per-gene maxima with RNA, top share,
normoblast share, and the share of genes whose maximum changes type between strategies (scaling, weighting,
non-linear effects). Then the paired comparisons and the decision rule of the plan.

Run:  python analyses/donor_level/run.py     (writes donor_level.csv, donor_effects.csv, donor_summary.csv, decision.txt)
"""
import sys, time, warnings
import os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import binomtest, wilcoxon

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from benchmark_aggregation import type_mean, m_raw, m_zscale, m_pseudobulk_cpm, m_depth_matched, m_cpm, m_lognorm  # noqa

H5AD = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac")) / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"
MIN_CELLS, MIN_DONOR_CELLS, MIN_TYPES, SEED, NBOOT = 100, 20, 5, 42, 10_000


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


a = ad.read_h5ad(H5AD)
obs = a.obs
lab_all = obs["cell_type"].astype(str).values
vc = pd.Series(lab_all).value_counts()
types_all = sorted(vc.index[vc >= MIN_CELLS])
dep = obs["ATAC_atac_fragments"].values.astype(float)
donor = obs["DonorID"].astype(str).values

# deposited gene activity -> integer counts (as in 06_benchmark_bmmc.py)
D = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64)
genes = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str)
E = D.copy(); E.data = np.expm1(E.data)
n = np.diff(E.indptr); assert (n > 0).all()
unit = np.minimum.reduceat(E.data, E.indptr[:-1])
C = E.copy(); C.data = C.data / np.repeat(unit, n)
assert np.abs(C.data - np.rint(C.data)).max() < 1e-3
C.data = np.rint(C.data); X = C.astype(np.float32).tocsr(); D = D.astype(np.float32).tocsr()
gex = (a.var["feature_types"] == "GEX").values
Xr = sp.csr_matrix(a.layers["counts"][:, gex]).astype(np.float32)
rna_genes = a.var_names[gex].astype(str).values
rmap = {g: i for i, g in enumerate(rna_genes)}
del a, E, C

rng = np.random.default_rng(SEED)
STRATS = [("raw_mean", lambda M, Dm, l, t: m_raw(M, l, t)),
          ("zscale_mean", lambda M, Dm, l, t: m_zscale(M, l, t)),
          ("lognorm_mean", lambda M, Dm, l, t: m_lognorm(M, l, t)),
          ("deposited_mean", lambda M, Dm, l, t: type_mean(Dm, l, t)),
          ("pseudobulk_cpm", lambda M, Dm, l, t: m_pseudobulk_cpm(M, l, t)),
          ("cpm_mean", lambda M, Dm, l, t: m_cpm(M, l, t)),
          ("depth_matched", lambda M, Dm, l, t: m_depth_matched(M, l, t, rng)[0])]

rows, erows = [], []
for d in sorted(set(donor)):
    base = (donor == d) & np.isin(lab_all, types_all)
    cnt = pd.Series(lab_all[base]).value_counts()
    types = sorted(cnt.index[cnt >= MIN_DONOR_CELLS])
    if len(types) < MIN_TYPES:
        log(f"donor {d}: {len(types)} types with >= {MIN_DONOR_CELLS} cells, not analyzed"); continue
    k = base & np.isin(lab_all, types)
    lab = lab_all[k]; Xk, Dk, Xrk = X[k], D[k], Xr[k]
    expressed = np.asarray(Xk.sum(0)).ravel() > 0
    R = m_cpm(Xrk, lab, types)
    det = np.asarray((Xrk > 0).mean(0)).ravel()
    srt = np.sort(R, 0); inf_all = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0)
    pairs = [(i, rmap[g]) for i, g in enumerate(genes) if g in rmap and expressed[i] and det[rmap[g]] >= 0.01]
    ai = np.array([p[0] for p in pairs]); ri = np.array([p[1] for p in pairs])
    r_arg, inf = R[:, ri].argmax(0), inf_all[ri]
    rna_share = np.bincount(r_arg, minlength=len(types)) / len(r_arg)
    nb = types.index("Normoblast") if "Normoblast" in types else None
    argmax = {}
    for name, fn in STRATS:
        P = fn(Xk, Dk, lab, types)
        arg = P[:, expressed].argmax(0); argmax[name] = arg
        share = np.bincount(arg, minlength=len(types)) / arg.size
        a_arg = P[:, ai].argmax(0)
        rows.append(dict(donor=d, method=name, n_cells=int(k.sum()), n_types=len(types), n_informative=int(inf.sum()),
                         rna_agree_informative=float((a_arg[inf] == r_arg[inf]).mean()),
                         top_share=float(share.max()), top_type=types[int(share.argmax())],
                         normoblast_share=float(share[nb]) if nb is not None else np.nan,
                         rna_normoblast_share=float(rna_share[nb]) if nb is not None else np.nan))
    for eff, (m1, m2) in {"scaling (raw -> pooled CPM)": ("raw_mean", "pseudobulk_cpm"),
                          "weighting (pooled CPM -> CP10K)": ("pseudobulk_cpm", "cpm_mean"),
                          "non-linear (CP10K -> log mean)": ("cpm_mean", "lognorm_mean")}.items():
        erows.append(dict(donor=d, effect=eff, share_changed=float((argmax[m1] != argmax[m2]).mean())))
    r = {x["method"]: x for x in rows[-len(STRATS):]}
    log(f"donor {d}: {int(k.sum())} cells, {len(types)} types, {int(inf.sum())} informative; agreement raw "
        f"{r['raw_mean']['rna_agree_informative']:.3f} log {r['lognorm_mean']['rna_agree_informative']:.3f} "
        f"pooled {r['pseudobulk_cpm']['rna_agree_informative']:.3f} CP10K {r['cpm_mean']['rna_agree_informative']:.3f}")

T = pd.DataFrame(rows); T.to_csv(HERE / "donor_level.csv", index=False)
F = pd.DataFrame(erows); F.to_csv(HERE / "donor_effects.csv", index=False)
W = T.pivot(index="donor", columns="method", values="rna_agree_informative")
brng = np.random.default_rng(SEED)


def paired(a_, b_):
    diff = (W[a_] - W[b_]).values
    boot = np.array([np.median(brng.choice(diff, diff.size, replace=True)) for _ in range(NBOOT)])
    wins = int((diff > 0).sum())
    return dict(comparison=f"{a_} - {b_}", donors=int(diff.size), wins=wins, ties=int((diff == 0).sum()),
                median_diff=float(np.median(diff)), ci_lo=float(np.quantile(boot, 0.025)), ci_hi=float(np.quantile(boot, 0.975)),
                min_diff=float(diff.min()), max_diff=float(diff.max()),
                sign_p=float(binomtest(wins, int((diff != 0).sum()), 0.5, alternative="greater").pvalue),
                wilcoxon_p=float(wilcoxon(diff, alternative="greater", method="exact").pvalue))


S = pd.DataFrame([paired("cpm_mean", "raw_mean"), paired("pseudobulk_cpm", "raw_mean"),
                  paired("cpm_mean", "lognorm_mean"), paired("depth_matched", "raw_mean")])
S.to_csv(HERE / "donor_summary.csv", index=False)
print(S.round(4).to_string(index=False))

nd = len(W)
w1, w2 = int(S.loc[0, "wins"]), int(S.loc[1, "wins"])
if nd >= 10 and w1 >= 9 and w2 >= 9:
    verdict = "SUPPORTED"
elif w1 <= 7 or w2 <= 7:
    verdict = "NOT SUPPORTED"
else:
    verdict = "INCONCLUSIVE (between the rules)"
Nb = T[T.method.isin(["cpm_mean", "pseudobulk_cpm"]) & T.normoblast_share.notna()]
nb_c = Nb[Nb.method == "cpm_mean"]
lines = [f"donors analyzed: {nd}",
         f"primary: CP10K mean > raw mean in {w1}/{nd}; pooled CPM > raw mean in {w2}/{nd} -> {verdict}",
         f"normoblast (donors with >= 20 normoblasts: {len(nb_c)}): CP10K share above RNA share in "
         f"{int((nb_c.normoblast_share > nb_c.rna_normoblast_share).sum())}; CP10K share {nb_c.normoblast_share.min():.3f}-"
         f"{nb_c.normoblast_share.max():.3f}, RNA {nb_c.rna_normoblast_share.min():.3f}-{nb_c.rna_normoblast_share.max():.3f}"]
for eff, g in F.groupby("effect"):
    lines.append(f"{eff}: median {g.share_changed.median():.3f}, range {g.share_changed.min():.3f}-{g.share_changed.max():.3f}")
(HERE / "decision.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
