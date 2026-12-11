"""POST HOC (after the verdict; not part of the rule). Pooled CPM and CP10K.
 A. bone marrow: the deposited Signac gene-activity matrix on the same genes and cells (the peak-based G0 is weaker than it)
 B. bone marrow: links learned on 5 donors, evaluated on the other 5 donors (5 random donor splits)
 C. per-split G4 minus best of G0-G3"""
from evaluate import *
import anndata as ad
m = Multi("bone_marrow"); rows = []
a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"); Eo = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); Eo.data = np.expm1(Eo.data)
unit = np.minimum.reduceat(Eo.data, Eo.indptr[:-1]); Eo.data = np.rint(Eo.data / np.repeat(unit, np.diff(Eo.indptr))); Xd = Eo.astype(np.float32).tocsr()[m.pos]
gd = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str); ig = first_index(gd); S2 = [g for g in m.S if g in ig]; keep = np.array([i for i, g in enumerate(m.S) if g in ig])
print("shared genes also in the deposited matrix:", len(S2), "of", m.n, "informative among them", int(m.inf[keep].sum()))
dd = E.Data("bone_marrow", Xd[:, [ig[g] for g in S2]], np.asarray(Xd.sum(1)).ravel(), np.array(S2), m.lab, np.ones(len(m.lab)))
for tag, Pdict in (("deposited (Signac)", dd.profiles(np.arange(len(m.lab)))[0]),):
    for me in METHODS:
        P = Pdict[me]; arg = P.argmax(0); inf = m.inf[keep]; ra = m.rna_arg[keep]; rows.append(dict(check="A", dataset="bone_marrow", definition=tag, method=me, rna_consistency=float((arg[inf] == ra[inf]).mean()), n=int(inf.sum())))
for k in DEFS:
    P, _ = m.D[k].profiles(np.arange(len(m.lab)))
    for me in METHODS:
        Q = P[me][:, keep]; inf = m.inf[keep]; ra = m.rna_arg[keep]; rows.append(dict(check="A", dataset="bone_marrow", definition=k + " (same genes)", method=me, rna_consistency=float((Q.argmax(0)[inf] == ra[inf]).mean()), n=int(inf.sum())))
# B donor split
donor = a.obs["DonorID"].astype(str).values[m.pos]; D10 = sorted(set(donor)); X, cand = links("bone_marrow", m)
class S: pass
for s in range(5):
    r = np.random.default_rng([s, 5]); tr_d = set(r.choice(D10, 5, replace=False)); tr = np.isin(donor, list(tr_d))
    # reuse g4_split with a fixed train mask: temporarily patch the type-wise half split
    orig = m.li.copy()
    def split(m_, X_, cand_, tr_mask):
        te = np.where(~tr_mask)[0]; tri = np.where(tr_mask)[0]; rp = np.asarray(X_.sum(1)).ravel(); PN = (sp.diags((1e4 / np.maximum(rp, 1)).astype(np.float32)) @ X_).tocsr()
        RN = (sp.diags((1e4 / np.maximum(np.asarray(m_.Xr.sum(1)).ravel(), 1)).astype(np.float32)) @ m_.Xr).tocsr()[:, m_.ri]; groups = []; rg = np.random.default_rng(s)
        for t in range(len(m_.types)):
            q = rg.permutation(tri[m_.li[tri] == t])
            if len(q): groups += [np.sort(x) for x in np.array_split(q, max(1, len(q) // 50))]
        M = sp.csr_matrix((np.concatenate([np.full(len(g), 1 / len(g), np.float32) for g in groups]), (np.repeat(np.arange(len(groups)), [len(g) for g in groups]), np.concatenate(groups))), shape=(len(groups), len(m_.lab)))
        A = np.log1p((M @ PN).toarray()); Rm = np.log1p((M @ RN).toarray()); Az = A - A.mean(0); Az /= np.maximum(np.sqrt((Az ** 2).sum(0)), 1e-6); Rz = Rm - Rm.mean(0); Rz /= np.maximum(np.sqrt((Rz ** 2).sum(0)), 1e-6)
        Sel = sp.csr_matrix((np.ones(len(te), np.float32), (m_.li[te], np.arange(len(te)))), shape=(len(m_.types), len(te))); tot = np.asarray(Sel @ rp[te]).ravel(); nt = np.asarray(Sel.sum(1)).ravel(); has = nt >= 20
        Q = (Sel @ X_[te]).toarray() / np.maximum(tot, 1)[:, None] * 1e6; GA = np.zeros((len(m_.types), m_.n))
        for gi, c in enumerate(cand_):
            if len(c): w = Rz[:, gi] @ Az[:, c]; GA[:, gi] = Q[:, c] @ np.where(w > .1, w, 0.0)
        Rb = np.full((len(m_.types), m_.n), -1.0); hi = [i for i in range(len(m_.types)) if has[i]]; Rb[hi] = B.m_cpm(m_.Xr[te], m_.lab[te], [m_.types[i] for i in hi])[:, m_.ri]; srt = np.sort(Rb, 0); inf = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0); ra = Rb.argmax(0); out = {}
        for k, d in m_.D.items():
            P, _ = d.profiles(te); q = P["pseudobulk_cpm"][:, : m_.n].copy(); q[~has] = -1; out[k] = float((q.argmax(0)[inf] == ra[inf]).mean())
        GA[~has] = -1; out["G4"] = float((GA.argmax(0)[inf] == ra[inf]).mean()); return out, int(inf.sum()), int(has.sum())
    o, n, nt = split(m, X, cand, tr); best = max(DEFS, key=lambda k: o[k]); rows.append(dict(check="B", dataset="bone_marrow donor split", definition=f"split {s}: best {best} {o[best]:.3f}, G4 {o['G4']:.3f}", method="pseudobulk_cpm", rna_consistency=o["G4"] - o[best], n=n))
pd.DataFrame(rows).to_csv(RES / "posthoc.csv", index=False); print(pd.DataFrame(rows).round(3).to_string())
