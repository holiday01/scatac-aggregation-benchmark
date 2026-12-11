#!/usr/bin/env python3
"""
Independent re-implementation of the agreement read-out of run.py (no import from tools/benchmark_aggregation.py):
type profiles by an indicator-matrix product in float64, for the raw mean, CP10K mean and pooled CPM.
(1) all donors together must reproduce analyses/normal_tissues/bmmc_benchmark.csv;
(2) each donor alone must reproduce donor_level.csv.
Run:  python analyses/donor_level/validate.py
"""
import os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

HERE = Path(__file__).resolve().parent
H5AD = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac")) / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"
TOL = 0.005

a = ad.read_h5ad(H5AD)
lab_all = a.obs["cell_type"].astype(str).values
donor = a.obs["DonorID"].astype(str).values
vc = pd.Series(lab_all).value_counts(); types_all = sorted(vc.index[vc >= 100])
E = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); E.data = np.expm1(E.data)
X = sp.diags(1.0 / np.array([E.data[E.indptr[i]:E.indptr[i + 1]].min() for i in range(E.shape[0])])) @ E
X.data = np.rint(X.data); X = sp.csr_matrix(X)
genes = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str)
gex = (a.var["feature_types"] == "GEX").values
Xr = sp.csr_matrix(a.layers["counts"][:, gex]).astype(np.float64)
rna_genes = a.var_names[gex].astype(str).values
del a, E


def profiles(M, lab, types):
    G = sp.csr_matrix((np.ones(len(lab)), ([types.index(t) for t in lab], np.arange(len(lab)))), shape=(len(types), len(lab)))
    n = np.asarray(G.sum(1)).ravel()[:, None]
    rs = np.asarray(M.sum(1)).ravel()
    S = np.asarray((G @ M).todense())
    return {"raw_mean": S / n,
            "cpm_mean": np.asarray((G @ (sp.diags(1e4 / rs) @ M)).todense()) / n,
            "pseudobulk_cpm": S / S.sum(1, keepdims=True) * 1e6}


def agreement(k, types):
    lab = lab_all[k]; Xk, Xrk = X[k], Xr[k]
    R = profiles(Xrk, lab, types)["cpm_mean"]
    det = np.asarray((Xrk > 0).mean(0)).ravel()
    srt = np.sort(R, 0); inf_all = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0)
    expressed = np.asarray(Xk.sum(0)).ravel() > 0
    pos = pd.Series(np.arange(len(rna_genes)), index=rna_genes)
    shared = np.array([i for i, g in enumerate(genes) if g in pos.index and expressed[i] and det[pos[g]] >= 0.01])
    ri = pos[genes[shared]].values
    r_arg, inf = R[:, ri].argmax(0), inf_all[ri]
    return {m: float((P[:, shared].argmax(0)[inf] == r_arg[inf]).mean()) for m, P in profiles(Xk, lab, types).items()}


bad = 0
B = pd.read_csv(HERE.parent / "normal_tissues" / "bmmc_benchmark.csv").set_index("method")
got = agreement(np.isin(lab_all, types_all), types_all)
for m, v in got.items():
    ref = B.loc[m, "argmax_agree_informative"]; ok = abs(v - ref) <= TOL; bad += not ok
    print(f"all donors  {m:15} {v:.4f}  published {ref:.4f}  {'ok' if ok else 'DIFFERS'}")
T = pd.read_csv(HERE / "donor_level.csv", dtype={"donor": str})
for d in sorted(set(donor)):
    base = (donor == d) & np.isin(lab_all, types_all)
    cnt = pd.Series(lab_all[base]).value_counts(); types = sorted(cnt.index[cnt >= 20])
    got = agreement(base & np.isin(lab_all, types), types)
    for m, v in got.items():
        ref = T[(T.donor == d) & (T.method == m)].rna_agree_informative.item(); ok = abs(v - ref) <= TOL; bad += not ok
        print(f"donor {d}  {m:15} {v:.4f}  run.py {ref:.4f}  {'ok' if ok else 'DIFFERS'}")
print("ALL REPRODUCED" if bad == 0 else f"{bad} VALUES DIFFER")
