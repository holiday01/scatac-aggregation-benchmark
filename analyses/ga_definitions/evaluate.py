"""RNA-consistency and marker recovery per gene-activity definition (PLAN.md)."""
from galib import *
METHODS = ["pseudobulk_cpm", "cpm_mean"]


# ── inputs ───────────────────────────────────────────────────────────────────
def rna_set(name):
    """cells, labels, RNA counts of a multiome set (same selections as error_decomposition)."""
    import scanpy as sc
    if name in ("PBMC", "brain"):
        proc, h5, labcsv, psrc = {"PBMC": (PROX["PBMC"], "data/raw/multiome_pbmc10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5",
                                           str(Path(__file__).resolve().parents[2]) + "/analyses/multiome/rna_labels.csv", str(Path(__file__).resolve().parents[2]) + "/analyses/multiome/03_benchmark_multiome.py"),
                                  "brain": (PROX["brain"], "data/raw/multiome_brain3k/human_brain_3k_filtered_feature_bc_matrix.h5",
                                            str(Path(__file__).resolve().parents[2]) + "/analyses/normal_tissues/brain3k_rna_labels.csv", str(Path(__file__).resolve().parents[2]) + "/analyses/normal_tissues/05_benchmark_brain.py")}[name]
        ldf = pd.read_csv(BASE / labcsv, index_col=0); ldf = ldf[ldf.cell_type != "dropped"]
        obs = ad.read_h5ad(BASE / proc, backed="r").obs_names; ids = ldf.index.intersection(obs); lab = ldf.loc[ids, "cell_type"].values.astype(str)
        rna = sc.read_10x_h5(BASE / h5, gex_only=True); rna.var_names_make_unique(); rna = rna[ids].copy()
        return dict(ids=np.array(ids, dtype=str), lab=lab, types=sorted(set(lab)), Xr=sp.csr_matrix(rna.X).astype(np.float32), rg=rna.var_names.astype(str).values,
                    panel={g: set(v) for g, v in E.script_panel(BASE / psrc).items()}, pos=None, dep=None)
    a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"); lab_all = a.obs["cell_type"].astype(str).values
    vc = pd.Series(lab_all).value_counts(); k = np.isin(lab_all, vc.index[vc >= 100]); gex = (a.var.feature_types == "GEX").values
    return dict(ids=a.obs_names.values.astype(str)[k], lab=lab_all[k], types=sorted(set(lab_all[k])), Xr=sp.csr_matrix(a.layers["counts"][:, gex]).astype(np.float32)[k],
                rg=a.var_names[gex].astype(str).values, panel={}, pos=np.where(k)[0], dep=None)


def aligned(name, key, ids):
    X, genes, obs = load_def(name, key); pos = {o: i for i, o in enumerate(obs)}
    return X[[pos[i] for i in ids]], genes


def first_index(genes):
    d = {}
    for i, g in enumerate(genes): d.setdefault(g, i)
    return d


# ── multiome ─────────────────────────────────────────────────────────────────
class Multi:
    def __init__(self, name):
        self.name = name; r = rna_set(name); self.__dict__.update(r); log(f"{name}: {len(self.lab)} cells, {len(self.types)} types")
        self.li = np.array([self.types.index(x) for x in self.lab])
        raw = {k: aligned(name, k, self.ids) for k in DEFS}; idx = {k: first_index(g) for k, (X, g) in raw.items()}
        det = np.asarray((self.Xr > 0).mean(0)).ravel(); R = B.m_cpm(self.Xr, self.lab, self.types); rm = {g: i for i, g in enumerate(self.rg)}
        csum = {k: np.asarray(X.sum(0)).ravel() for k, (X, g) in raw.items()}
        S = [g for g in self.rg if det[rm[g]] >= .01 and all(g in idx[k] and csum[k][idx[k][g]] > 0 for k in DEFS)]
        mk = [g for g in self.panel if g not in S and all(g in idx[k] for k in DEFS)]
        self.S, self.ri = np.array(S), np.array([rm[g] for g in S]); self.n = len(S); self.cols_genes = np.array(S + mk)
        self.R = R[:, self.ri]; srt = np.sort(self.R, 0); self.inf = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0); self.rna_arg = self.R.argmax(0)
        self.D = {}
        for k, (X, g) in raw.items():
            c = [idx[k][x] for x in self.cols_genes]; self.D[k] = E.Data(name, X[:, c], np.asarray(X.sum(1)).ravel(), self.cols_genes, self.lab, np.ones(len(self.lab)), panel=self.panel)
        log(f"{name}: {self.n} shared genes, {int(self.inf.sum())} informative, markers {sum(g in set(self.cols_genes) for g in self.panel)}")


def rna_items(P, m):
    return (P[:, : m.n].argmax(0)[m.inf] == m.rna_arg[m.inf]).astype(float)


def evaluate_multi(m, rows, items):
    allidx = np.arange(len(m.lab))
    for k, d in m.D.items():
        P, _ = d.profiles(allidx)
        for me in METHODS:
            it = rna_items(P[me], m); items[(m.name, k, me)] = it
            rec = dict(dataset=m.name, definition=k, method=me, rna_consistency=float(it.mean()), n_informative=len(it))
            if m.panel:
                kp, mi = E.marker_items(P[me], d); rec.update(markers_correct=int(mi.sum()), markers_total=len(mi))
            rows.append(rec)


# ── supervised peak links (G4) ───────────────────────────────────────────────
def peak_set(name, ids):
    import scanpy as sc
    if name in ("PBMC", "brain"):
        h = {"PBMC": "data/raw/multiome_pbmc10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5", "brain": "data/raw/multiome_brain3k/human_brain_3k_filtered_feature_bc_matrix.h5"}[name]
        m = sc.read_10x_h5(BASE / h, gex_only=False); pk = (m.var.feature_types == "Peaks").values; names = m.var_names[pk].astype(str); m = m[ids].copy(); X = sp.csr_matrix(m.X)[:, pk].astype(np.float32)
        return X, names
    a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"); pk = (a.var.feature_types == "ATAC").values
    return sp.csr_matrix(a.layers["counts"][:, pk]).astype(np.float32)[ids], a.var_names[pk].astype(str)


def links(name, m):
    """peak indices per gene (within 100 kb of the TSS)"""
    ids = m.ids if name != "bone_marrow" else m.pos
    X, pnames = peak_set(name, ids); c, s, e = parse_peaks(pnames); mid = (s + e) // 2; G = gene_list().set_index("gene"); tss = G.tss.to_dict(); chrom = G.chrom.to_dict(); by = {x: np.where(c == x)[0] for x in pd.unique(c)}
    cand = []
    for g in m.S:
        if g not in tss or chrom[g] not in by: cand.append(np.empty(0, int)); continue
        pk = by[chrom[g]]; cand.append(pk[np.abs(mid[pk] - tss[g]) <= 100_000])
    return X.tocsr(), cand


def g4_split(m, X, cand, seed):
    """learn links on half of the cells; return gene items for the test half for every definition and G4"""
    rng = np.random.default_rng(seed); train = np.zeros(len(m.lab), bool)
    for t in range(len(m.types)):
        q = np.where(m.li == t)[0]; rng.shuffle(q); train[q[: len(q) // 2]] = True
    te = np.where(~train)[0]; tr = np.where(train)[0]; rp = np.asarray(X.sum(1)).ravel(); PN = (sp.diags((1e4 / np.maximum(rp, 1)).astype(np.float32)) @ X).tocsr()
    RN = (sp.diags((1e4 / np.maximum(np.asarray(m.Xr.sum(1)).ravel(), 1)).astype(np.float32)) @ m.Xr).tocsr()[:, m.ri]
    # metacells of ~50 training cells within type
    groups = []
    for t in range(len(m.types)):
        q = rng.permutation(tr[m.li[tr] == t]); n = max(1, len(q) // 50)
        groups += [np.sort(x) for x in np.array_split(q, n)]
    M = sp.csr_matrix((np.concatenate([np.full(len(g), 1 / len(g), np.float32) for g in groups]), (np.repeat(np.arange(len(groups)), [len(g) for g in groups]), np.concatenate(groups))), shape=(len(groups), len(m.lab)))
    A = np.log1p((M @ PN).toarray()); Rm = np.log1p((M @ RN).toarray())
    Az = A - A.mean(0); Az /= np.maximum(np.sqrt((Az ** 2).sum(0)), 1e-6); Rz = Rm - Rm.mean(0); Rz /= np.maximum(np.sqrt((Rz ** 2).sum(0)), 1e-6)
    Xt = X[te]; lt = m.li[te]
    Sel = sp.csr_matrix((np.ones(len(te), np.float32), (lt, np.arange(len(te)))), shape=(len(m.types), len(te)))
    tot = np.asarray(Sel @ rp[te]).ravel(); nt = np.asarray(Sel.sum(1)).ravel()
    Q = {"pseudobulk_cpm": (Sel @ Xt).toarray() / np.maximum(tot, 1)[:, None] * 1e6, "cpm_mean": (Sel @ PN[te]).toarray() / np.maximum(nt, 1)[:, None]}
    GA = {k: np.zeros((len(m.types), m.n)) for k in Q}; n_link = 0
    for gi, c in enumerate(cand):
        if len(c) == 0: continue
        w = Rz[:, gi] @ Az[:, c]; w = np.where(w > 0.1, w, 0.0); n_link += int((w > 0).sum())
        for k in Q: GA[k][:, gi] = Q[k][:, c] @ w
    # test-half RNA reference
    Xrt = m.Xr[te]; Rb = B.m_cpm(Xrt, m.lab[te], m.types)[:, m.ri]; srt = np.sort(Rb, 0); inf = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0); arg = Rb.argmax(0)
    out = {}
    for k, d in m.D.items():
        P, _ = d.profiles(te)
        for me in METHODS: out[(k, me)] = (P[me][:, : m.n].argmax(0)[inf] == arg[inf]).astype(float)
    for me in METHODS: out[("G4", me)] = (GA[me].argmax(0)[inf] == arg[inf]).astype(float)
    return out, int(inf.sum()), n_link


# ── dev markers ──────────────────────────────────────────────────────────────
def evaluate_dev(rows, items):
    for name in DEV:
        ids, lab, dep, panel, _ = labels(name); raw = {k: aligned(name, k, ids) for k in DEFS}; idx = {k: first_index(g) for k, (X, g) in raw.items()}
        genes = [g for g in panel if all(g in idx[k] for k in DEFS)]
        for k, (X, g) in raw.items():
            d = E.Data(name, X[:, [idx[k][x] for x in genes]], np.asarray(X.sum(1)).ravel(), genes, lab, dep, panel={g: panel[g] for g in genes}); P, _ = d.profiles(np.arange(len(lab)))
            for me in METHODS:
                keep, it = E.marker_items(P[me], d); items[("dev", name, k, me)] = it
                rows.append(dict(dataset=name, definition=k, method=me, markers_correct=int(it.sum()), markers_total=len(it)))
        log(f"{name}: {len(genes)}/{len(panel)} panel genes in all definitions")


def main():
    rows, items, g4 = [], {}, []
    evaluate_dev(rows, items)
    for name in MULTI:
        m = Multi(name); evaluate_multi(m, rows, items)
        X, cand = links(name, m); log(f"{name}: links ready, {sum(len(c) > 0 for c in cand)} genes with candidate peaks")
        acc = {}
        for s in SEEDS:
            out, n, nl = g4_split(m, X, cand, s); log(f"  {name} split {s}: {n} informative genes, {nl} links, " + "  ".join(f"{k[0]} {out[k].mean():.3f}" for k in out if k[1] == METHODS[0]))
            for k, v in out.items(): acc.setdefault(k, []).append(v)
        for me in METHODS:
            for k in DEFS + ["G4"]: g4.append(dict(dataset=name, definition=k, method=me, acc_mean=float(np.mean([v.mean() for v in acc[(k, me)]])), acc_min=float(np.min([v.mean() for v in acc[(k, me)]])), acc_max=float(np.max([v.mean() for v in acc[(k, me)]]))))
            best = max(DEFS, key=lambda k: np.mean([v.mean() for v in acc[(k, me)]]))
            # paired difference, pooling the items of the five test halves
            diff = np.concatenate([acc[("G4", me)][i] - acc[(best, me)][i] for i in range(len(SEEDS))]); rng = np.random.default_rng(0); b = diff[rng.integers(0, len(diff), (2000, len(diff)))].mean(1)
            g4.append(dict(dataset=name, definition=f"G4_minus_best({best})", method=me, acc_mean=float(diff.mean()), acc_min=float(np.percentile(b, 2.5)), acc_max=float(np.percentile(b, 97.5))))
        del m, X, cand
    pd.DataFrame(rows).to_csv(RES / "scores.csv", index=False); pd.DataFrame(g4).to_csv(RES / "g4.csv", index=False)
    # paired differences vs G0
    d = []
    for name in MULTI:
        for k in DEFS[1:]:
            for me in METHODS:
                g, lo, hi = E.boot_mean_diff(items[(name, k, me)], items[(name, "G0", me)], np.random.default_rng(0)); d.append(dict(dataset=name, definition=k, method=me, rna_gain=g, lo=lo, hi=hi))
    for k in DEFS[1:]:
        for me in METHODS:
            c = np.concatenate([items[("dev", n, k, me)] for n in DEV]); c0 = np.concatenate([items[("dev", n, "G0", me)] for n in DEV]); g, lo, hi = E.boot_mean_diff(c, c0, np.random.default_rng(0))
            d.append(dict(dataset="dev markers", definition=k, method=me, rna_gain=g, lo=lo, hi=hi, n=len(c), correct=int(c.sum()), correct_g0=int(c0.sum())))
    pd.DataFrame(d).to_csv(RES / "gains.csv", index=False); log("done")


if __name__ == "__main__":
    main()
