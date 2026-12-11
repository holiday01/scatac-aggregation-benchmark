"""Step 3: estimators on the dev count matrices, and RNA agreement on the multiome sets (read-out only)."""
from common import *
from scipy.stats import spearmanr

A = pd.read_csv(RES / "step1a_alpha_by_type.csv")
EL = A[A.eligible]
dev_alpha = {c: float(EL[EL.cohort == c].alpha_global.median()) for c in COHORTS}
pooled_alpha = float(EL.alpha_global.median())
log(f"dataset alpha_hat {dev_alpha}; pooled {pooled_alpha:.3f}")
rows, shares, mrows = [], [], []


def score(cohort, est, P, types, expressed, dep, lab, panel, gidx, agree=None, extra=None):
    sh = share_of(P, expressed)
    md = np.array([dep[lab == t].mean() for t in types]); mm = np.array([np.median(dep[lab == t]) for t in types])
    rec = dict(cohort=cohort, method=est, top_share=float(sh.max()), top_type=types[int(sh.argmax())],
               rho_mean_depth=float(spearmanr(md, sh)[0]), rho_median_depth=float(spearmanr(mm, sh)[0]),
               share_sd=float(sh.std()))
    if panel:
        arg = {g: types[int(P[:, gidx[g]].argmax())] for g in panel}
        rec.update(markers_correct=int(sum(arg[g] == panel[g] for g in panel)), markers_total=len(panel))
    if agree is not None: rec.update(agree)
    rows.append({**rec, **(extra or {})})
    for t, v in zip(types, sh): shares.append(dict(cohort=cohort, method=est, cell_type=t, share=float(v), mean_depth=float(dep[lab == t].mean())))


# ── dev ──────────────────────────────────────────────────────────────────────
for name in COHORTS:
    D = load_dev(name); ok = np.isfinite(D["dep"]) & (D["dep"] > 0)
    X, lab, dep, types = D["X"][ok], D["lab"][ok], D["dep"][ok], D["types"]
    genes = D["genes"]; gidx = {g: i for i, g in enumerate(genes)}
    expressed = np.asarray(X.sum(0)).ravel() > 0
    panel = {g: t for g, t in D["panel"].items() if g in gidx and t in types}
    for est, P in estimators(X, lab, types, dep, dev_alpha[name]).items():
        score(name, est, P, types, expressed, dep, lab, panel, gidx, extra=dict(alpha_hat=dev_alpha[name]))
    log(f"{name} done")


# ── multiome RNA agreement ───────────────────────────────────────────────────
def rna_agree(P, R, ai, ri, inf):
    a, r = P[:, ai].argmax(0), R[:, ri].argmax(0)
    return dict(rna_agree_all=float((a == r).mean()), rna_agree_informative=float((a[inf] == r[inf]).mean()), n_informative=int(inf.sum()))


def run_multiome(name, X, genes, lab, dep, types, Xr, rgenes):
    R = B.m_cpm(Xr, lab, types); det = np.asarray((Xr > 0).mean(0)).ravel()
    srt = np.sort(R, 0); inf0 = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0)
    expressed = np.asarray(X.sum(0)).ravel() > 0
    rmap = {g: i for i, g in enumerate(rgenes)}
    pr = [(i, rmap[g]) for i, g in enumerate(genes) if g in rmap and expressed[i] and det[rmap[g]] >= 0.01]
    ai, ri = np.array([p[0] for p in pr]), np.array([p[1] for p in pr]); inf = inf0[ri]
    for est, P in estimators(X, lab, types, dep, pooled_alpha).items():
        score(name, est, P, types, expressed, dep, lab, {}, {}, agree=rna_agree(P, R, ai, ri, inf), extra=dict(alpha_hat=pooled_alpha))
    log(f"{name}: {len(ai)} shared genes, {int(inf.sum())} informative")


import scanpy as sc  # noqa: E402
for name, proc, h5, labcsv in [
    ("PBMC", "data/processed/multiome_pbmc10k/pbmc10k_geneactivity_proximal.h5ad",
     "data/raw/multiome_pbmc10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5",
     str(Path(__file__).resolve().parents[2]) + "/analyses/multiome/rna_labels.csv"),
    ("brain", "data/processed/multiome_brain3k/brain3k_geneactivity_proximal.h5ad",
     "data/raw/multiome_brain3k/human_brain_3k_filtered_feature_bc_matrix.h5",
     str(Path(__file__).resolve().parents[2]) + "/analyses/normal_tissues/brain3k_rna_labels.csv")]:
    ldf = pd.read_csv(BASE / labcsv, index_col=0); ldf = ldf[ldf.cell_type != "dropped"]
    a = ad.read_h5ad(BASE / proc); ids = ldf.index.intersection(a.obs_names)
    a = a[ids].copy(); lab = ldf.loc[ids, "cell_type"].values.astype(str); types = sorted(set(lab))
    rna = sc.read_10x_h5(BASE / h5, gex_only=True); rna.var_names_make_unique(); rna = rna[ids].copy()
    run_multiome(name, sp.csr_matrix(a.X).astype(np.float32), a.var_names.astype(str).values, lab,
                 a.obs["n_fragment"].values.astype(float), types, sp.csr_matrix(rna.X).astype(np.float32), rna.var_names.astype(str).values)
    del a, rna

a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad")
lab_all = a.obs["cell_type"].astype(str).values; vc = pd.Series(lab_all).value_counts()
types = sorted(vc.index[vc >= 100]); k = np.isin(lab_all, types)
E = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); E.data = np.expm1(E.data)
unit = np.minimum.reduceat(E.data, E.indptr[:-1]); E.data = np.rint(E.data / np.repeat(unit, np.diff(E.indptr)))
X = E.astype(np.float32).tocsr()[k]
genes = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str)
gex = (a.var["feature_types"] == "GEX").values
run_multiome("bone_marrow", X, genes, lab_all[k], a.obs["ATAC_atac_fragments"].values.astype(float)[k], types,
             sp.csr_matrix(a.layers["counts"][:, gex]).astype(np.float32)[k], a.var_names[gex].astype(str).values)
pd.DataFrame(rows).to_csv(RES / "step3_dev_compare.csv", index=False)
pd.DataFrame(shares).to_csv(RES / "step3_shares.csv", index=False)
log("done")
