"""Shared code for the gene-activity-definition test (see PLAN.md). Dev + multiome only."""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "error_decomposition"))
import edlib as E  # noqa: E402  (Data class, metrics, marker panels; nothing is written by importing it)
from edlib import B, BASE, GTF, SEEDS, log, spearmanr  # noqa: E402,F401
RES, FIG, CACHE = HERE / "results", HERE / "figures", HERE / "cache"
DEFS = ["G0", "G1", "G2", "G3"]
MULTI = ["PBMC", "brain", "bone_marrow"]
DEV = ["HCC", "COAD", "NSCLC"]
ENH = {"HCC": "data/processed/integrated/atac_hcc_geneactivity_enhancer.h5ad", "COAD": "data/processed/COAD/coad_geneactivity_enhancer.h5ad",
       "NSCLC": "data/processed/LUAD/luad_geneactivity_enhancer.h5ad", "PBMC": "data/processed/multiome_pbmc10k/pbmc10k_geneactivity_enhancer.h5ad",
       "brain": "data/processed/multiome_brain3k/brain3k_geneactivity_enhancer.h5ad"}
PROX = {"HCC": "data/processed/integrated/atac_hcc_geneactivity_proximal.h5ad", "COAD": "data/processed/COAD/coad_geneactivity_proximal.h5ad",
        "NSCLC": "data/processed/LUAD/luad_geneactivity_proximal.h5ad", "PBMC": "data/processed/multiome_pbmc10k/pbmc10k_geneactivity_proximal.h5ad",
        "brain": "data/processed/multiome_brain3k/brain3k_geneactivity_proximal.h5ad"}


def gene_list():
    """protein-coding genes of GENCODE v38 (first entry per name) as a data frame with TSS"""
    rows = []
    with open(GTF) as f:
        for line in f:
            if line[0] == "#": continue
            p = line.split("\t")
            if p[2] != "gene" or 'gene_type "protein_coding"' not in p[8]: continue
            rows.append((p[0], int(p[3]), int(p[4]), p[6], p[8].split('gene_name "')[1].split('"')[0]))
    g = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "gene"]).drop_duplicates("gene").reset_index(drop=True)
    g["tss"] = np.where(g.strand == "+", g.start, g.end); return g


def windows(genes, kind):
    """(lo, hi) window per gene for peak overlap; kind G0 body+2kb upstream, G2 TSS+-1kb, G3 body"""
    if kind == "G0": lo = np.where(genes.strand == "+", genes.start - 2000, genes.start); hi = np.where(genes.strand == "+", genes.end, genes.end + 2000)
    elif kind == "G2": lo, hi = genes.tss.values - 1000, genes.tss.values + 1000
    elif kind == "G3": lo, hi = genes.start.values, genes.end.values
    return np.asarray(lo), np.asarray(hi)


def peak_gene_matrix(chrom, st, en, genes, kind):
    """peaks x genes. G0/G2/G3: overlap indicator; G1: exp(-d/5 kb) of the peak midpoint within 100 kb of the body."""
    chrom = np.asarray(chrom); mid = (st + en) // 2; wi, wj, wv = [], [], []; by = {c: np.where(chrom == c)[0] for c in pd.unique(genes.chrom)}
    lo, hi = (None, None) if kind == "G1" else windows(genes, kind)
    for gi, g in enumerate(genes.itertuples(index=False)):
        pk = by.get(g.chrom)
        if pk is None or len(pk) == 0: continue
        if kind == "G1":
            m = pk[(mid[pk] >= g.start - 100_000) & (mid[pk] <= g.end + 100_000)]
            d = np.where(mid[m] < g.start, g.start - mid[m], np.where(mid[m] > g.end, mid[m] - g.end, 0)); wi.extend(m); wj.extend([gi] * len(m)); wv.extend(np.exp(-d / 5000))
        else:
            m = pk[(en[pk] >= lo[gi]) & (st[pk] <= hi[gi])]; wi.extend(m); wj.extend([gi] * len(m)); wv.extend(np.ones(len(m)))
    return sp.csr_matrix((wv, (wi, wj)), shape=(len(chrom), len(genes)))


def parse_peaks(names):
    """'chr1:1-2' or 'chr1-1-2' -> chrom, start, end arrays"""
    ch, s, e = [], [], []
    for x in names:
        if ":" in x: c, se = x.split(":"); a, b = se.split("-")
        else: c, a, b = x.rsplit("-", 2)
        ch.append(c); s.append(int(a)); e.append(int(b))
    return np.array(ch), np.array(s), np.array(e)


def load_cache(name, key):
    d = np.load(CACHE / f"{name}_{key}.npz", allow_pickle=True)
    X = sp.csr_matrix((d["data"], d["indices"], d["indptr"]), shape=tuple(d["shape"]))
    return X, d["genes"].astype(str), d["obs"].astype(str)


def save_cache(name, key, X, genes, obs):
    X = X.tocsr(); np.savez(CACHE / f"{name}_{key}.npz", data=X.data, indices=X.indices, indptr=X.indptr, shape=np.array(X.shape), genes=np.array(genes, dtype=str), obs=np.array(obs, dtype=str))


def load_def(name, key):
    """(X csr cells x genes, genes, obs) of a definition; G0/G1 existing matrices (not for bone marrow), otherwise cache"""
    if name != "bone_marrow" and key in ("G0", "G1"):
        a = ad.read_h5ad(BASE / (PROX if key == "G0" else ENH)[name]); X = (a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)).tocsr().astype(np.float32)
        return X, a.var_names.astype(str).values, a.obs_names.values.astype(str)
    X, g, o = load_cache(name, key); return X.astype(np.float32), g, o


def labels(name):
    """cells (obs names), labels, depth, types, panel, RNA (multiome) -- same selections as the previous tests"""
    if name in DEV:
        cohort, rel = E.DEV[name]; a = ad.read_h5ad(BASE / rel, backed="r"); lab = a.obs["cell_type"].astype(str).values
        ok = ~pd.isna(a.obs["cell_type"].values) & (lab != "nan"); lab = lab[ok]
        if cohort == "HCC": lab = np.where(lab == "B_cell", "Endothelial_stromal", np.where(lab == "DC", "B_cell", lab))
        return a.obs_names.values.astype(str)[ok], lab, B.true_depth(cohort, a.obs_names.values[ok]), {g: {t} for g, t in B.PANEL[cohort].items() if t in set(lab)}, None
    raise ValueError(name)
