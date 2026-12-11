"""POST HOC. Bone marrow: deposited matrix vs peak-based definitions and G4 on the SAME test halves and genes as the rule."""
from evaluate import *
m = Multi("bone_marrow"); a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"); Eo = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); Eo.data = np.expm1(Eo.data)
unit = np.minimum.reduceat(Eo.data, Eo.indptr[:-1]); Eo.data = np.rint(Eo.data / np.repeat(unit, np.diff(Eo.indptr))); Xd = Eo.astype(np.float32).tocsr()[m.pos]
gd = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str); ig = first_index(gd); keep = np.array([i for i, g in enumerate(m.S) if g in ig]); dd = E.Data("bone_marrow", Xd[:, [ig[m.S[i]] for i in keep]], np.asarray(Xd.sum(1)).ravel(), m.S[keep], m.lab, np.ones(len(m.lab)))
X, cand = links("bone_marrow", m); rows = []
for s in SEEDS:
    rng = np.random.default_rng(s); train = np.zeros(len(m.lab), bool)
    for t in range(len(m.types)):
        q = np.where(m.li == t)[0]; rng.shuffle(q); train[q[: len(q) // 2]] = True
    te = np.where(~train)[0]
    # same inf / arg as g4_split
    Xrt = m.Xr[te]; Rb = B.m_cpm(Xrt, m.lab[te], m.types)[:, m.ri]; srt = np.sort(Rb, 0); inf = ((srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0))[keep]; arg = Rb.argmax(0)[keep]
    out, _, _ = g4_split(m, X, cand, s)                         # recomputes G4 on this split (same rng seed)
    P, _ = dd.profiles(te); rec = dict(split=s)
    rec["deposited"] = float((P["pseudobulk_cpm"].argmax(0)[inf] == arg[inf]).mean())
    for k in DEFS:
        q, _ = m.D[k].profiles(te); rec[k] = float((q["pseudobulk_cpm"][:, keep].argmax(0)[inf] == arg[inf]).mean())
    # G4 on the same genes: redo the GA by the same code path (argmax over all genes, then subset)
    rows.append(rec)
T = pd.DataFrame(rows); T.to_csv(RES / "posthoc_deposited_vs_defs.csv", index=False); print(T.round(3).to_string()); print(T.mean().round(3).to_string())
