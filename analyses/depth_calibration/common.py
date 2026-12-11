"""Shared code for the depth-calibration Go/No-Go test (see PLAN.md). DEV DATA ONLY:
this file never opens the survey or atlas directories."""
import json, os, sys, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
import hdf5plugin  # noqa: F401  (needed to read the SnapATAC2 files)

HERE = Path(__file__).resolve().parent
BASE = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac"))  # downloaded and processed data
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))  # tools/ of this repository
import benchmark_aggregation as B  # noqa: E402

RES = HERE / "results"; RES.mkdir(exist_ok=True)
FIG = HERE / "figures"; FIG.mkdir(exist_ok=True)
GTF = os.environ.get("GENCODE_GTF", "/mnt/10t/holiday/hnsc_analysis/gencode.v38.annotation.gtf")
COHORTS = {"HCC": ("HCC", "data/processed/integrated/atac_hcc_geneactivity_proximal.h5ad"),
           "COAD": ("COAD", "data/processed/COAD/coad_geneactivity_proximal.h5ad"),
           "NSCLC": ("LUAD", "data/processed/LUAD/luad_geneactivity_proximal.h5ad")}
SEEDS = [0, 1, 2, 3, 4]
NBINS, MIN_CELLS, MIN_RANGE = 10, 500, 2.0
N_BOOT_PER_SEED, N_BOOT_GENE_PER_SEED = 200, 20


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def load_dev(name):
    """count matrix, genes, labels (HCC relabelled as in the paper), depth, obs_names."""
    cohort, rel = COHORTS[name]
    a = ad.read_h5ad(BASE / rel)
    lab = a.obs["cell_type"].astype(str).values
    keep = ~pd.isna(a.obs["cell_type"].values) & (lab != "nan")
    a = a[keep].copy(); lab = lab[keep]
    if cohort == "HCC":
        lab = np.where(lab == "B_cell", "Endothelial_stromal", np.where(lab == "DC", "B_cell", lab))
    X = (a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)).tocsr().astype(np.float32)
    dep = B.true_depth(cohort, a.obs_names.values)
    return dict(X=X, genes=a.var_names.astype(str).values, lab=lab, dep=dep, names=a.obs_names.values.astype(str),
                types=sorted(pd.unique(lab)), panel=B.PANEL[cohort])


# ── depth bins and alpha ─────────────────────────────────────────────────────
def depth_bins(d, nbins=NBINS):
    edges = np.quantile(d, np.linspace(0, 1, nbins + 1))
    return np.clip(np.searchsorted(edges[1:-1], d, side="right"), 0, nbins - 1)


def global_alpha(d, r, nbins=NBINS):
    """OLS slope of log(mean row sum) on log(mean depth) over depth-quantile bins."""
    b = depth_bins(d, nbins)
    x, y = [], []
    for k in range(nbins):
        m = b == k
        if m.any() and r[m].mean() > 0:
            x.append(np.log(d[m].mean())); y.append(np.log(r[m].mean()))
    x, y = np.array(x), np.array(y); xc = x - x.mean()
    return float((xc * (y - y.mean())).sum() / (xc ** 2).sum())


def is_eligible(d):
    return len(d) >= MIN_CELLS and np.quantile(d, .95) / np.quantile(d, .05) >= MIN_RANGE


def poisson_loglin(Y, n, x, iters=60):
    """Poisson log-linear fit per column: Y[k, g] ~ Poisson(n[k] * exp(a_g + alpha_g x_k)).
    Equivalent to log(mean) ~ alpha log(depth) without dropping zero bins."""
    Y = np.asarray(Y, float); n = np.asarray(n, float); x = np.asarray(x, float)
    xc = x - np.average(x, weights=n)
    al = np.ones(Y.shape[1]); a = np.log(Y.sum(0) / (n[:, None] * np.exp(xc[:, None] * al)).sum(0))
    for _ in range(iters):
        mu = n[:, None] * np.exp(np.clip(a + xc[:, None] * al, -40, 40))
        ra, rl = (Y - mu).sum(0), ((Y - mu) * xc[:, None]).sum(0)
        h11, h12, h22 = mu.sum(0), (mu * xc[:, None]).sum(0), (mu * xc[:, None] ** 2).sum(0)
        det = h11 * h22 - h12 ** 2 + 1e-12
        da = (h22 * ra - h12 * rl) / det; dl = (h11 * rl - h12 * ra) / det
        a += np.clip(da, -1, 1); al += np.clip(dl, -1, 1)
        if np.abs(dl).max() < 1e-8: break
    return al


def gene_alpha(Xt, d, gmask, nbins=NBINS):
    """per-gene alpha of a type's cells; Xt csr cells x genes, gmask genes to use."""
    b = depth_bins(d, nbins); k = np.unique(b)
    ind = sp.csr_matrix((np.ones(len(d)), (b, np.arange(len(d)))), shape=(nbins, len(d)))
    Y = (ind @ Xt[:, gmask]).toarray()
    n = np.bincount(b, minlength=nbins); D = np.bincount(b, weights=d, minlength=nbins) / np.maximum(n, 1)
    return poisson_loglin(Y[k], n[k], np.log(D[k]))


# ── aggregation ──────────────────────────────────────────────────────────────
def scale_cells(X, w): return sp.diags(np.asarray(w, dtype=np.float64).astype(np.float32)) @ X


def estimators(X, lab, types, dep, alpha):
    """dict name -> types x genes profile (count-scale; CP10K and pooled CPM are the paper's)."""
    cap = np.ones(len(lab))
    for t in types:
        m = lab == t
        q = np.quantile(dep[m], .95); cap[m] = np.minimum(1.0, q / dep[m])
    return {"raw_mean": B.m_raw(X, lab, types),
            "cpm_mean": B.m_cpm(X, lab, types),
            "pseudobulk_cpm": B.m_pseudobulk_cpm(X, lab, types),
            "calibrated": B.m_raw(scale_cells(X, dep ** -alpha), lab, types),
            "capped_mean": B.m_raw(scale_cells(X, cap), lab, types)}


def share_of(P, expressed):
    return np.bincount(P[:, expressed].argmax(0), minlength=P.shape[0]) / int(expressed.sum())
