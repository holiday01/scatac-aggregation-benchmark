"""Shared code for the error decomposition (see PLAN.md). Dev + multiome only; the survey and the
atlas directories are never opened."""
import os
import ast, sys, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
import hdf5plugin  # noqa: F401
from scipy.stats import spearmanr, rankdata

HERE = Path(__file__).resolve().parent
BASE = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac"))  # downloaded and processed data
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))  # tools/ of this repository
import benchmark_aggregation as B  # noqa: E402

RES = HERE / "results"; RES.mkdir(exist_ok=True)
FIG = HERE / "figures"; FIG.mkdir(exist_ok=True)
GTF = os.environ.get("GENCODE_GTF", "/mnt/10t/holiday/hnsc_analysis/gencode.v38.annotation.gtf")
SEEDS = [0, 1, 2, 3, 4]
FRACS = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0]
METHODS = ["raw_mean", "cpm_mean", "pseudobulk_cpm"]
DEV = {"HCC": ("HCC", "data/processed/integrated/atac_hcc_geneactivity_proximal.h5ad"),
       "COAD": ("COAD", "data/processed/COAD/coad_geneactivity_proximal.h5ad"),
       "NSCLC": ("LUAD", "data/processed/LUAD/luad_geneactivity_proximal.h5ad")}
MULTI = ["PBMC", "brain", "bone_marrow"]


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


# ── panels of the multiome sets: parsed from the existing scripts, the scripts are not executed ───
def script_panel(path):
    tree = ast.parse(Path(path).read_text()); ns = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id in ("T", "MYE", "OL", "NEU", "PANEL"):
                    exec(compile(ast.Module([node], []), "<panel>", "exec"), ns)
    return ns["PANEL"]


# ── datasets ─────────────────────────────────────────────────────────────────
class Data:
    """Cells x genes counts X restricted to `cols`; r = row sum over ALL genes; labels as type indices."""
    def __init__(self, name, X, r, genes, lab, dep, panel=None, rna=None, names=None):
        self.name, self.X, self.r, self.genes, self.dep = name, X.tocsr(), np.asarray(r, float), np.asarray(genes), np.asarray(dep, float)
        self.types = sorted(pd.unique(lab)); self.li = np.array([self.types.index(x) for x in lab]); self.lab = np.asarray(lab)
        self.panel = panel or {}; self.rna = rna; self.names = names
        self.Xn = (sp.diags((1e4 / np.maximum(self.r, 1)).astype(np.float32)) @ self.X).tocsr()

    def sel(self, idx):
        """types x cells 0/1 selection matrix"""
        return sp.csr_matrix((np.ones(len(idx), dtype=np.float32), (self.li[idx], idx)), shape=(len(self.types), len(self.lab)))

    def profiles(self, idx):
        S = self.sel(idx); n = np.asarray(S.sum(1)).ravel(); n1 = np.maximum(n, 1)
        tot = np.asarray(S @ self.r).ravel()
        raw = (S @ self.X).toarray() / n1[:, None]
        cp = (S @ self.Xn).toarray() / n1[:, None]
        pool = (S @ self.X).toarray() / np.maximum(tot, 1)[:, None] * 1e6
        return dict(raw_mean=raw, cpm_mean=cp, pseudobulk_cpm=pool), n


def load_dev(name):
    cohort, rel = DEV[name]
    a = ad.read_h5ad(BASE / rel); lab = a.obs["cell_type"].astype(str).values
    keep = ~pd.isna(a.obs["cell_type"].values) & (lab != "nan"); a = a[keep].copy(); lab = lab[keep]
    if cohort == "HCC":
        lab = np.where(lab == "B_cell", "Endothelial_stromal", np.where(lab == "DC", "B_cell", lab))
    X = (a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)).tocsr().astype(np.float32)
    dep = B.true_depth(cohort, a.obs_names.values); r = np.asarray(X.sum(1)).ravel()
    genes = a.var_names.astype(str).values; types = set(lab)
    panel = {g: {t} for g, t in B.PANEL[cohort].items() if t in types}
    keep_g = np.array([g in panel for g in genes])
    return Data(name, X[:, keep_g], r, genes[keep_g], lab, dep, panel=panel, names=a.obs_names.values.astype(str))


def load_multiome(name):
    """ATAC counts restricted to genes shared with RNA (paper's rules), RNA CP10K reference."""
    import scanpy as sc
    if name in ("PBMC", "brain"):
        proc, h5, labcsv, panel_src = {
            "PBMC": ("data/processed/multiome_pbmc10k/pbmc10k_geneactivity_proximal.h5ad", "data/raw/multiome_pbmc10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5",
                     str(Path(__file__).resolve().parents[2]) + "/analyses/multiome/rna_labels.csv", str(Path(__file__).resolve().parents[2]) + "/analyses/multiome/03_benchmark_multiome.py"),
            "brain": ("data/processed/multiome_brain3k/brain3k_geneactivity_proximal.h5ad", "data/raw/multiome_brain3k/human_brain_3k_filtered_feature_bc_matrix.h5",
                      str(Path(__file__).resolve().parents[2]) + "/analyses/normal_tissues/brain3k_rna_labels.csv", str(Path(__file__).resolve().parents[2]) + "/analyses/normal_tissues/05_benchmark_brain.py")}[name]
        ldf = pd.read_csv(BASE / labcsv, index_col=0); ldf = ldf[ldf.cell_type != "dropped"]
        a = ad.read_h5ad(BASE / proc); ids = ldf.index.intersection(a.obs_names); a = a[ids].copy()
        lab = ldf.loc[ids, "cell_type"].values.astype(str); dep = a.obs["n_fragment"].values.astype(float)
        rna = sc.read_10x_h5(BASE / h5, gex_only=True); rna.var_names_make_unique(); rna = rna[ids].copy()
        X, genes = sp.csr_matrix(a.X).astype(np.float32).tocsr(), a.var_names.astype(str).values
        Xr, rg = sp.csr_matrix(rna.X).astype(np.float32), rna.var_names.astype(str).values
        panel = {g: set(v) for g, v in script_panel(BASE / panel_src).items()}
        donor = None
    else:
        a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"); lab_all = a.obs["cell_type"].astype(str).values
        vc = pd.Series(lab_all).value_counts(); ty = vc.index[vc >= 100]; k = np.isin(lab_all, ty)
        E = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); E.data = np.expm1(E.data)
        unit = np.minimum.reduceat(E.data, E.indptr[:-1]); E.data = np.rint(E.data / np.repeat(unit, np.diff(E.indptr)))
        X = E.astype(np.float32).tocsr()[k]; genes = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str)
        gex = (a.var["feature_types"] == "GEX").values; Xr = sp.csr_matrix(a.layers["counts"][:, gex]).astype(np.float32)[k]
        rg = a.var_names[gex].astype(str).values; lab = lab_all[k]; dep = a.obs["ATAC_atac_fragments"].values.astype(float)[k]
        panel = {}; donor = a.obs["DonorID"].astype(str).values[k]
    r = np.asarray(X.sum(1)).ravel(); types = sorted(set(lab))
    R = B.m_cpm(Xr, lab, types); det = np.asarray((Xr > 0).mean(0)).ravel(); srt = np.sort(R, 0)
    inf0 = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0); expressed = np.asarray(X.sum(0)).ravel() > 0
    rmap = {g: i for i, g in enumerate(rg)}
    pr = [(i, rmap[g]) for i, g in enumerate(genes) if g in rmap and expressed[i] and det[rmap[g]] >= 0.01]
    ai, ri = np.array([p[0] for p in pr]), np.array([p[1] for p in pr])
    Rs = R[:, ri]; inf = inf0[ri]
    extra = sorted({i for g in panel for i in np.where(genes == g)[0]} - set(ai))
    cols = np.concatenate([ai, np.array(extra, int)]) if extra else ai
    d = Data(name, X[:, cols], r, genes[cols], lab, dep, panel=panel, names=a.obs_names.values[k] if name == "bone_marrow" else ids.values)
    d.n_shared = len(ai); d.R = Rs; d.inf = inf; d.rna_arg = Rs.argmax(0); d.Xr = Xr; d.rg_idx = ri; d.types = types
    d.li = np.array([types.index(x) for x in lab]); d.donor = donor; d.RX = Xr
    return d


# ── metrics ──────────────────────────────────────────────────────────────────
def marker_items(P, d):
    """1/0 per panel gene: argmax over types falls in an accepted type"""
    gi = {g: i for i, g in enumerate(d.genes)}
    keep = [g for g in d.panel if g in gi and d.panel[g] & set(d.types)]
    arg = [d.types[int(P[:, gi[g]].argmax())] for g in keep]
    return keep, np.array([a in d.panel[g] for g, a in zip(keep, arg)], float)


def rna_items(P, d):
    """1/0 per informative gene: ATAC argmax == RNA argmax"""
    arg = P[:, :d.n_shared].argmax(0)
    return (arg[d.inf] == d.rna_arg[d.inf]).astype(float)


def type_spearman(P, d):
    return float(np.mean([spearmanr(P[t, :d.n_shared], d.R[t])[0] for t in range(len(d.types))]))


def items(P, d):
    return rna_items(P, d) if hasattr(d, "n_shared") else marker_items(P, d)[1]


# ── statistics ───────────────────────────────────────────────────────────────
def boot_mean_diff(c100, c50, rng, n=2000):
    """item-level paired bootstrap of mean(c100 - c50)"""
    x = c100 - c50; idx = rng.integers(0, len(x), (n, len(x)))
    b = x[idx].mean(1); return float(x.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def half_diff(acc_items_by_type, depth_by_type, rng, n=2000):
    """(mean accuracy of the highest-depth half) minus (lowest-depth half); CI by bootstrapping items in types"""
    order = np.argsort(depth_by_type); k = len(order) // 2
    lo, hi = order[:k], order[-k:]
    def stat(rs):
        f = lambda ids: np.mean([rs[t].mean() for t in ids])
        return f(hi) - f(lo)
    est = stat(acc_items_by_type)
    boots = []
    for _ in range(n):
        rs = {t: v[rng.integers(0, len(v), len(v))] if len(v) else v for t, v in acc_items_by_type.items()}
        boots.append(stat(rs))
    return est, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5)), list(lo), list(hi)


def two_way(Y, a, b):
    """type II sums of squares (per column) for additive model Y ~ a + b; fractions of SS_a + SS_b + RSS."""
    def dummies(v, drop=True):
        u = np.unique(v); M = (v[:, None] == u[None]).astype(float); return M[:, 1:] if drop else M
    n = len(Y); one = np.ones((n, 1))
    def rss(M): Q, _ = np.linalg.qr(M); return ((Y - Q @ (Q.T @ Y)) ** 2).sum(0)
    full = rss(np.hstack([one, dummies(a), dummies(b)])); no_a = rss(np.hstack([one, dummies(b)])); no_b = rss(np.hstack([one, dummies(a)]))
    ssa, ssb = np.maximum(no_a - full, 0), np.maximum(no_b - full, 0); tot = ssa + ssb + full
    return ssa / tot, ssb / tot, full / tot


def mcfadden_cv(X, y, seeds=SEEDS, folds=5):
    """out-of-fold log losses (model, null) averaged over seeds -> per-item arrays for bootstrapping"""
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    m_ll, n_ll = np.zeros(len(y)), np.zeros(len(y))
    for s in seeds:
        for tr, te in StratifiedKFold(folds, shuffle=True, random_state=s).split(X, y):
            sc = StandardScaler().fit(X[tr]); lr = LogisticRegression(C=1e6, max_iter=1000).fit(sc.transform(X[tr]), y[tr])
            p = np.clip(lr.predict_proba(sc.transform(X[te]))[:, 1], 1e-6, 1 - 1e-6); p0 = np.clip(y[tr].mean(), 1e-6, 1 - 1e-6)
            m_ll[te] += -(y[te] * np.log(p) + (1 - y[te]) * np.log(1 - p)); n_ll[te] += -(y[te] * np.log(p0) + (1 - y[te]) * np.log(1 - p0))
    return m_ll / len(seeds), n_ll / len(seeds)


def mcfadden_r2(m, n, rng=None, B_=2000):
    r2 = 1 - m.sum() / n.sum()
    if rng is None: return r2
    idx = rng.integers(0, len(m), (B_, len(m))); b = 1 - m[idx].sum(1) / n[idx].sum(1)
    return float(r2), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))
