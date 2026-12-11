"""Build G2 (TSS +-1 kb) and G3 (gene body) for the fragment datasets and G0-G3 from peaks for NSCLC (G2,G3) and bone marrow."""
import argparse
from galib import *


def fragment_file(name):
    if name == "HCC": return [(BASE / "data/processed/integrated/_s90_work/hcc_fragments.h5ad", "")]
    if name == "COAD": return [(p, p.stem + "_") for p in sorted((BASE / "data/processed/COAD/_s92_work").glob("GSM*.h5ad"))]
    return [(BASE / {"PBMC": "data/processed/multiome_pbmc10k/fragments.h5ad", "brain": "data/processed/multiome_brain3k/fragments.h5ad"}[name], "")]


ARGS = {"G2": dict(upstream=1000, downstream=1000, include_gene_body=False), "G3": dict(upstream=0, downstream=0, include_gene_body=True)}


def build_fragments(name, key):
    import snapatac2 as snap
    parts, obs, genes = [], [], None
    for i, (p, pre) in enumerate(fragment_file(name)):
        tmp = CACHE / f"_tmp_{name}_{key}_{i}.h5ad"; tmp.unlink(missing_ok=True)
        d = snap.read(str(p), backed="r"); gm = snap.pp.make_gene_matrix(d, gene_anno=GTF, file=str(tmp), **ARGS[key])
        X = sp.csr_matrix(gm.X[:]).astype(np.float32); genes = list(gm.var_names); parts.append(X); obs += [pre + x for x in gm.obs_names]; gm.close(); d.close(); tmp.unlink(missing_ok=True)
    save_cache(name, key, sp.vstack(parts).tocsr(), genes, obs)


def build_nsclc(key):
    import scanpy as sc
    G = gene_list(); parts, obs = [], []
    for h5 in sorted((BASE / "data/raw/scATAC_LUAD/GSE270148").glob("*filtered_peak_bc_matrix.h5")):
        gsm = h5.name.split("_")[0]
        if gsm == "GSM8069377": continue
        a = sc.read_10x_h5(h5, gex_only=False); a.var_names_make_unique(); dep = np.asarray(a.X.sum(1)).ravel(); a = a[dep >= 1000].copy()
        c, s, e = parse_peaks(a.var_names); W = peak_gene_matrix(c, s, e, G, key); parts.append((sp.csr_matrix(a.X) @ W).tocsr().astype(np.float32)); obs += [f"{gsm}_{b}" for b in a.obs_names]
    save_cache("NSCLC", key, sp.vstack(parts).tocsr(), G.gene.values, obs)


def build_bmmc():
    a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad"); G = gene_list(); pk = (a.var.feature_types == "ATAC").values
    X = sp.csr_matrix(a.layers["counts"][:, pk]).astype(np.float32); c, s, e = parse_peaks(a.var_names[pk]); obs = a.obs_names.values.astype(str)
    for key in ("G0", "G1", "G2", "G3"):
        W = peak_gene_matrix(c, s, e, G, key); save_cache("bone_marrow", key, (X @ W).tocsr().astype(np.float32), G.gene.values, obs); log(f"bone_marrow {key} done, {W.nnz} links")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); a = ap.parse_args()
    for name in ("HCC", "COAD", "PBMC", "brain"):
        for key in ("G2", "G3"):
            if a.only and a.only != name: continue
            if (CACHE / f"{name}_{key}.npz").exists(): continue
            t0 = time.time(); build_fragments(name, key); log(f"{name} {key} {time.time() - t0:.0f}s")
    if not a.only or a.only == "NSCLC":
        for key in ("G2", "G3"):
            if not (CACHE / f"NSCLC_{key}.npz").exists(): build_nsclc(key); log(f"NSCLC {key}")
    if not a.only or a.only == "bone_marrow":
        if not (CACHE / "bone_marrow_G0.npz").exists(): build_bmmc()
    log("build done")
