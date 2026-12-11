"""Shared code for the blood-trait GWAS -> bone-marrow cell type test (see PLAN.md)."""
import os
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
BASE = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac"))  # downloaded and processed data
RES = HERE / "results"; RES.mkdir(exist_ok=True)
STRATS = ["raw_mean", "cpm_mean", "pseudobulk_cpm", "lognorm_mean", "coverage_matched"]
TOP_FRAC, FDR, MIN_CELLS = 0.10, 0.05, 20
HIGH3 = ["G/M prog", "MK/E prog", "pDC"]

GROUPS = {
    "E": (["Red blood cell count", "Hemoglobin", "Hematocrit", "Mean corpuscular volume", "Mean corpuscular hemoglobin",
           "Mean corpuscular hemoglobin concentration", "Mean spheric corpuscular volume", "Red cell distribution width",
           "Reticulocyte count", "Reticulocyte fraction of red cells", "High light scatter reticulocyte count",
           "High light scatter reticulocyte percentage of red cells", "Immature fraction of reticulocytes",
           "Mean reticulocyte volume"],
          {"Proerythroblast", "Erythroblast", "Normoblast"}),
    "P": (["Platelet count", "Mean platelet volume", "Platelet distribution width", "Plateletcrit"], {"MK/E prog"}),
    "M": (["Monocyte count", "Monocyte percentage of white cells"], {"CD14+ Mono", "CD16+ Mono"}),
    "L": (["Lymphocyte count", "Lymphocyte percentage of white cells"],
          {"CD4+ T activated", "CD4+ T naive", "CD8+ T", "CD8+ T naive", "NK", "ILC", "Naive CD20+ B",
           "Transitional B", "B1 B", "Plasma cell", "Lymph prog"}),
    "G": (["Neutrophil count", "Neutrophil percentage of white cells", "Eosinophil count",
           "Eosinophil percentage of white cells", "Basophil count", "Basophil percentage of white cells"], {"G/M prog"}),
}
EXCLUDED = ["White blood cell count"]


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


# ── data ─────────────────────────────────────────────────────────────────────
def load_bm():
    import anndata as ad, hdf5plugin  # noqa: F401
    a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad")
    E = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); E.data = np.expm1(E.data)
    unit = np.minimum.reduceat(E.data, E.indptr[:-1]); E.data = np.rint(E.data / np.repeat(unit, np.diff(E.indptr)))
    X = E.astype(np.float32).tocsr()
    genes = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str)
    lab = a.obs["cell_type"].astype(str).values; donor = a.obs["DonorID"].astype(str).values
    det = np.asarray((X > 0).mean(0)).ravel()
    return X, genes, lab, donor, det


def profiles(X, lab, types, seed=0):
    """Profiles on the FULL gene matrix (row sums over all genes), returned as types x genes."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))  # tools/ of this repository
    import benchmark_aggregation as B
    out = {"raw_mean": B.m_raw(X, lab, types), "cpm_mean": B.m_cpm(X, lab, types),
           "pseudobulk_cpm": B.m_pseudobulk_cpm(X, lab, types), "lognorm_mean": B.m_lognorm(X, lab, types)}
    out["coverage_matched"], _ = B.m_depth_matched(X, lab, types, np.random.default_rng(seed))
    return {k: np.asarray(v, dtype=np.float64) for k, v in out.items()}


# ── gene sets ────────────────────────────────────────────────────────────────
def in_mhc(locs):
    for l in str(locs).split(";"):
        if ":" in l:
            c, p = l.split(":", 1)
            try:
                if c == "6" and 25_000_000 <= int(p) <= 34_000_000: return True
            except ValueError:
                pass
    return False


def assoc_genes(df):
    """Filtered associations -> set of mapped genes (PLAN filters)."""
    p = pd.to_numeric(df["p_value"], errors="coerce")
    k = (p <= 5e-8) & (df["multi_snp"] != "True") & (df["interaction"] != "True") & ~df["locations"].map(in_mhc)
    gs = set()
    for s in df.loc[k, "mapped_genes"].fillna(""):
        gs |= {g.strip() for g in str(s).split(";") if g.strip()}
    return gs


def group_sets(tsv, universe, shared="drop"):
    df = pd.read_csv(tsv, sep="\t", dtype=str)
    U = set(universe); raw = {}
    for g, (traits, _) in GROUPS.items():
        missing = set(traits) - set(df["trait"])
        assert not missing, (g, missing)
        raw[g] = assoc_genes(df[df["trait"].isin(traits)]) & U
    if shared == "drop":
        cnt = pd.Series([x for s in raw.values() for x in s]).value_counts()
        multi = set(cnt.index[cnt > 1])
        sets = {g: s - multi for g, s in raw.items()}
    else:
        sets = raw
    height = assoc_genes(df[df["accession"] == "GCST90245843"]) & U
    return sets, height, raw


# ── analyses ─────────────────────────────────────────────────────────────────
def specificity(P):
    s = P.sum(0, keepdims=True); s[s == 0] = 1.0
    return P / s


def top_sets(P, frac=TOP_FRAC):
    """types x genes boolean: top `frac` of genes by specificity within each type (stable order)."""
    S = specificity(P); n = int(round(frac * P.shape[1])); M = np.zeros_like(S, dtype=bool)
    for t in range(S.shape[0]):
        M[t, np.argsort(-S[t], kind="stable")[:n]] = True
    return M


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def fisher_greater(a, n_set, n_top, N):
    """one-sided Fisher p for overlap a between a set of size n_set and a top set of size n_top in N genes"""
    return hypergeom.sf(np.asarray(a) - 1, N, n_set, n_top)


def odds(a, b, c, d):
    a, b, c, d = (np.asarray(x, float) + 0.5 for x in (a, b, c, d))
    return a * d / (b * c)


def a1(M, gmask):
    """M types x genes top-set mask, gmask genes bool -> p, q, OR per type"""
    N = M.shape[1]; n_set = int(gmask.sum()); n_top = M.sum(1)
    a = (M & gmask[None, :]).sum(1)
    p = fisher_greater(a, n_set, n_top, N)
    OR = odds(a, n_set - a, n_top - a, N - n_set - (n_top - a))
    return p, bh(p), OR


def zrows(P):
    mu = P.mean(0, keepdims=True); sd = P.std(0, keepdims=True); sd[sd == 0] = 1.0
    return (P - mu) / sd


def a2(Z, gmask):
    return Z[:, gmask].mean(1)


def top_of(types, p, OR):
    o = sorted(range(len(types)), key=lambda t: (p[t], -OR[t]))
    return o[0]


def eval_group(P, M, Z, types, gmask, expected):
    exp_idx = [i for i, t in enumerate(types) if t in expected]
    oth_idx = [i for i in range(len(types)) if i not in exp_idx]
    p, q, OR = a1(M, gmask)
    t1 = top_of(types, p, OR); lp = -np.log10(np.maximum(p, 1e-300))
    margin1 = (lp[exp_idx].max() if exp_idx else np.nan) - lp[oth_idx].max()
    sc = a2(Z, gmask); t2 = int(np.argmax(sc))
    margin2 = (sc[exp_idx].max() if exp_idx else np.nan) - sc[oth_idx].max()
    arg = P.argmax(0); is_exp = np.isin(arg, exp_idx)
    a = int((is_exp & gmask).sum()); b = int((~is_exp & gmask).sum()); c = int((is_exp & ~gmask).sum()); d = int((~is_exp & ~gmask).sum())
    p3 = fisher_greater(a, a + b, a + c, a + b + c + d)
    return dict(n_genes=int(gmask.sum()), a1_top=types[t1], a1_p=float(p[t1]), a1_q=float(q[t1]),
                a1_correct=bool(types[t1] in expected and q[t1] < FDR), a1_margin=float(margin1),
                a1_sig=";".join(types[i] for i in np.where(q < FDR)[0]),
                a2_top=types[t2], a2_correct=bool(types[t2] in expected), a2_margin=float(margin2),
                a3_or=float(odds(a, b, c, d)), a3_p=float(p3), a3_share=a / max(a + b, 1), a3_bg=(a + c) / max(a + b + c + d, 1))
