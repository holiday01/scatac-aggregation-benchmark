"""Step 1b: thin fragments (HCC, COAD) or peak counts (NSCLC) of the top-quartile-depth cells of each
eligible type and rebuild the gene matrix. Alpha = slope of log(mean row sum) on log(fraction)."""
import argparse, os
from concurrent.futures import ProcessPoolExecutor
from common import *

FRACS = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0]


def selected(D):
    """index arrays of top-quartile cells per eligible type"""
    out = {}
    for t in D["types"]:
        m = np.where((D["lab"] == t) & np.isfinite(D["dep"]) & (D["dep"] > 0))[0]
        if is_eligible(D["dep"][m]):
            q = np.quantile(D["dep"][m], .75); out[t] = m[D["dep"][m] >= q]
    return out


def thin_csr(F, frac, rng):
    """keep each stored fragment (non-zero) independently with probability frac; F csr with data=length."""
    if frac >= 1: return F
    k = rng.random(F.nnz) < frac
    c = np.concatenate([[0], np.cumsum(k)]); indptr = c[F.indptr]
    return sp.csr_matrix((F.data[k], F.indices[k], indptr), shape=F.shape)


def gm_rowsums(base, F, rows_, frac, seed):
    import snapatac2 as snap
    rng = np.random.default_rng([seed, int(frac * 1000)])
    G = thin_csr(F, frac, rng)
    a = ad.AnnData(obs=base["obs"], obsm={"fragment_paired": G}, uns={"reference_sequences": base["ref"]})
    gm = snap.pp.make_gene_matrix(a, gene_anno=GTF, upstream=2000, downstream=0, include_gene_body=True)
    M = sp.csr_matrix(gm.X).astype(np.float64)
    return M, gm.var_names.astype(str).values


def load_fragments(name, want):
    """dict file-> (AnnData base, csr fragments, cell positions) for the cells in `want` (obs names)."""
    out = []
    if name == "HCC":
        files = [(BASE / "data/processed/integrated/_s90_work/hcc_fragments.h5ad", "")]
    else:
        files = [(p, p.stem + "_") for p in sorted((BASE / "data/processed/COAD/_s92_work").glob("GSM*.h5ad"))]
    for p, pre in files:
        a = ad.read_h5ad(p)
        nm = np.array([pre + x for x in a.obs_names])
        sel = np.where(np.isin(nm, want))[0]
        if len(sel) == 0: continue
        F = a.obsm["fragment_paired"].tocsr()[sel]
        out.append((nm[sel], dict(obs=pd.DataFrame(index=[str(i) for i in range(len(sel))]), ref=a.uns["reference_sequences"]), F))
        del a
    return out


_G = {}


def _job(args):
    """one (file, frac, seed): returns row sums per cell and the per-type gene totals"""
    fi, frac, seed = args
    nm, base, F = _G["files"][fi]
    M, genes = gm_rowsums(base, F, None, frac, seed)
    rs = np.asarray(M.sum(1)).ravel()
    gt = {t: np.asarray(M[np.isin(nm, names)].sum(0)).ravel() for t, names in _G["by_type"].items()}
    return fi, frac, seed, nm, rs, gt, genes


def run_fragments(name, D, workers):
    sel = selected(D)
    want = np.concatenate([D["names"][v] for v in sel.values()])
    files = load_fragments(name, want)
    _G["files"] = files
    _G["by_type"] = {t: D["names"][v] for t, v in sel.items()}
    jobs = [(fi, f, s) for fi in range(len(files)) for f in FRACS for s in (SEEDS if f < 1 else [0])]
    log(f"{name}: {len(want)} cells in {len(files)} files, {len(jobs)} jobs")
    rs, tot = [], {}
    import multiprocessing as mp
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("fork")) as ex:
        for fi, f, s, nm, r, gt, genes in ex.map(_job, jobs):
            rs.append(pd.DataFrame(dict(cell=nm, frac=f, seed=s, rowsum=r)))
            for t, v in gt.items():
                tot[(t, f, s)] = tot.get((t, f, s), 0) + v
            tot["genes"] = genes
    return sel, pd.concat(rs), tot


def run_nsclc(D, workers):
    sel = selected(D)
    want = set(np.concatenate([D["names"][v] for v in sel.values()]))
    genes = []
    with open(GTF) as f:
        for line in f:
            if line[0] == "#": continue
            p = line.split("\t")
            if p[2] != "gene" or 'gene_type "protein_coding"' not in p[8]: continue
            s, e, st = int(p[3]), int(p[4]), p[6]
            genes.append((p[0], *((s - 2000, e) if st == "+" else (s, e + 2000)), p[8].split('gene_name "')[1].split('"')[0]))
    G = pd.DataFrame(genes, columns=["chrom", "ps", "pe", "gene"]).drop_duplicates("gene").reset_index(drop=True)
    assert list(G.gene) == list(D["genes"])
    import scanpy as sc
    by = {t: set(D["names"][v]) for t, v in sel.items()}
    rs, tot = [], {}
    for h5 in sorted((BASE / "data/raw/scATAC_LUAD/GSE270148").glob("*filtered_peak_bc_matrix.h5")):
        gsm = h5.name.split("_")[0]
        if gsm == "GSM8069377": continue
        a = sc.read_10x_h5(h5, gex_only=False); a.var_names_make_unique()
        nm = np.array([f"{gsm}_{b}" for b in a.obs_names])
        k = np.where(np.isin(nm, list(want)))[0]
        if len(k) == 0: continue
        nmk = nm[k]; P = sp.csr_matrix(a.X)[k].astype(np.int64)
        v = pd.Series(a.var_names)
        chrom = v.str.split(":").str[0].values; se = v.str.split(":").str[1].str.split("-")
        st = se.str[0].astype(int).values; en = se.str[1].astype(int).values
        W_i, W_j = [], []
        for c in pd.unique(G.chrom):
            pk = np.where(chrom == c)[0]
            if len(pk) == 0: continue
            for gi in np.where(G.chrom.values == c)[0]:
                hit = pk[(en[pk] >= G.ps[gi]) & (st[pk] <= G.pe[gi])]
                W_i.extend(hit); W_j.extend([gi] * len(hit))
        W = sp.csr_matrix((np.ones(len(W_i)), (W_i, W_j)), shape=(P.shape[1], len(G)))
        for f in FRACS:
            for s in (SEEDS if f < 1 else [0]):
                rng = np.random.default_rng([s, int(f * 1000)])
                T = P.copy()
                if f < 1: T.data = rng.binomial(T.data, f); T.eliminate_zeros()
                M = (T.astype(np.float64) @ W).tocsr()
                rs.append(pd.DataFrame(dict(cell=nmk, frac=f, seed=s, rowsum=np.asarray(M.sum(1)).ravel())))
                for t, names in by.items():
                    mm = np.isin(nmk, list(names))
                    if mm.any(): tot[(t, f, s)] = tot.get((t, f, s), 0) + np.asarray(M[mm].sum(0)).ravel()
        log(f"  NSCLC {gsm}: {len(k)} cells")
    tot["genes"] = np.array(G.gene)
    return sel, pd.concat(rs), tot


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--cohorts", nargs="*", default=list(COHORTS)); ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    allrows, gout = [], []
    for name in args.cohorts:
        D = load_dev(name)
        if args.limit:
            rng = np.random.default_rng(0); k = np.sort(rng.choice(len(D["lab"]), args.limit, replace=False))
            D = {**D, "X": D["X"][k], "lab": D["lab"][k], "dep": D["dep"][k], "names": D["names"][k]}
        sel, rs, tot = run_nsclc(D, args.workers) if name == "NSCLC" else run_fragments(name, D, args.workers)
        rs["cell_type"] = ""
        cell2type = {c: t for t, v in sel.items() for c in D["names"][v]}
        rs["cell_type"] = rs.cell.map(cell2type)
        # check: at fraction 1 the recomputed row sums equal the stored matrix
        stored = pd.Series(np.asarray(D["X"].sum(1)).ravel(), index=D["names"])
        full = rs[rs.frac == 1].set_index("cell").rowsum
        dev = float((full - stored[full.index]).abs().max())
        log(f"{name}: full-depth row sums vs stored matrix: max abs diff {dev:.3f}")
        genes = tot.pop("genes")
        for t in sel:
            w = rs[rs.cell_type == t]
            mm = w.groupby(["frac", "seed"]).rowsum.mean()
            xs, ys = [], []
            for f in FRACS:
                v = [mm[(f, s)] for s in (SEEDS if f < 1 else [0])]
                xs.append(np.log(f)); ys.append(np.mean(np.log(v)))
            slope = np.polyfit(xs, ys, 1)[0]
            per_seed = [np.polyfit([np.log(f) for f in FRACS], [np.log(mm[(f, s if f < 1 else 0)]) for f in FRACS], 1)[0] for s in SEEDS]
            ref = next(iter(tot.values()))
            Y = np.vstack([sum(tot[(t, f, s)] for s in (SEEDS if f < 1 else [0])) / (len(SEEDS) if f < 1 else 1) for f in FRACS])
            g = np.where(Y[-1] >= 50)[0]
            # thinning is deterministic in expectation; per-gene slopes over fractions
            ga = poisson_loglin(np.maximum(Y[:, g], 1e-9), np.ones(len(FRACS)), np.log(FRACS))
            allrows.append(dict(cohort=name, cell_type=t, n_cells=len(sel[t]), alpha_thin=slope, alpha_min=min(per_seed),
                                alpha_max=max(per_seed), n_genes=len(g), gene_alpha_median=float(np.median(ga)),
                                gene_alpha_q25=float(np.quantile(ga, .25)), gene_alpha_q75=float(np.quantile(ga, .75)),
                                full_depth_check_maxdiff=dev))
            log(f"  {name} {t}: alpha_thin={slope:.4f} (seeds {min(per_seed):.4f}-{max(per_seed):.4f}); gene median {np.median(ga):.4f}")
            for f in FRACS:
                for s in (SEEDS if f < 1 else [0]):
                    gout.append(dict(cohort=name, cell_type=t, frac=f, seed=s, mean_rowsum=float(mm[(f, s)])))
    pd.DataFrame(allrows).to_csv(RES / "step1b_thinning.csv", index=False)
    pd.DataFrame(gout).to_csv(RES / "step1b_curves.csv", index=False)
    log("done")
