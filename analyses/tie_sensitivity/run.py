#!/usr/bin/env python3
"""
Tie sensitivity of the top share (post hoc, 2026-12-11).

Every read-out in the article assigns a gene to the cell type holding its maximum with numpy's argmax,
which breaks ties by the first type in the sorted list of type names. This script asks whether that
rule moves any reported top share. For every matrix and strategy it counts the expressed genes whose
maximum is shared exactly by two or more types and recomputes the top share two other ways:
fractional (each tied type receives 1/m of the gene) and excluding tied genes.

Matrices, labels, filters and aggregation functions are those of the scripts that produced the
article's tables:
  cancer   the six cancer-associated matrices and the negative control (tools/benchmark_aggregation.py)
  atlas    26 non-tumor tissues x two gene-activity models (analyses/normal_tissues/02_benchmark_catlas.py)
  bmmc     ten-donor bone-marrow multiome (analyses/normal_tissues/06_benchmark_bmmc.py), with the
           per-gene agreement with RNA restricted to RNA-informative genes
  survey   nine public matrices (tools/aggregation_checks.py, min_cells=100, as in verify_aggregation_checks.py)
The coverage-matched control draws its own random thinning here (seed 42), so its first-type top share
agrees with the article only closely, not exactly.

Run:  python analyses/tie_sensitivity/run.py [cancer atlas bmmc survey]
Writes analyses/tie_sensitivity/tie_sensitivity.csv and prints a summary.
"""
import sys, time, importlib.util, warnings
import os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import benchmark_aggregation as B        # noqa: E402
import aggregation_checks as AC          # noqa: E402

SEED = 42
OUT = HERE / "tie_sensitivity.csv"


def log(m): print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def tie_readout(P, expressed):
    """First-type, fractional and tie-excluded shares of the per-gene maxima over the expressed genes."""
    Q = P[:, expressed]
    k, g = Q.shape
    mx = Q.max(0)
    at_max = Q == mx[None, :]
    m = at_max.sum(0)
    tied = m > 1
    first = np.bincount(Q.argmax(0), minlength=k) / g
    frac = (at_max / m[None, :]).sum(1) / g
    untied = np.bincount(Q[:, ~tied].argmax(0), minlength=k) / max(int((~tied).sum()), 1)
    return dict(n_expressed=int(g), n_tied=int(tied.sum()), frac_tied=float(tied.mean()),
                top_first=float(first.max()), top_type_first=int(first.argmax()),
                top_fractional=float(frac.max()), top_type_fractional=int(frac.argmax()),
                top_untied=float(untied.max()), top_type_untied=int(untied.argmax())), tied


def record(rows, family, matrix, method, types, P, expressed, extra=None):
    r, tied = tie_readout(P, expressed)
    for key in ("top_type_first", "top_type_fractional", "top_type_untied"):
        r[key] = types[r[key]]
    r.update(family=family, matrix=matrix, method=method, n_types=len(types))
    if extra:
        r.update(extra(tied))
    rows.append(r)
    log(f"  {matrix} {method}: tied {r['n_tied']}/{r['n_expressed']}; top {r['top_first']:.4f} first, "
        f"{r['top_fractional']:.4f} fractional, {r['top_untied']:.4f} untied")


def run_cancer(rows):
    rng = np.random.default_rng(SEED)
    for cohort, model, rel, labcol in B.MATRICES:
        a = ad.read_h5ad(B.BASE / rel)
        lab = a.obs[labcol].astype(str).values
        keep = ~pd.isna(a.obs[labcol].values) & (lab != "nan")
        a = a[keep].copy(); lab = a.obs[labcol].astype(str).values
        if cohort == "HCC":   # same relabelling as benchmark_aggregation.py
            lab = np.where(lab == "B_cell", "Endothelial_stromal", np.where(lab == "DC", "B_cell", lab))
        X = (a.X if sp.issparse(a.X) else sp.csr_matrix(a.X)).tocsr().astype(np.float32)
        counts = bool(X.min() >= 0 and np.allclose(X.data[:100000], np.rint(X.data[:100000])))
        types = sorted(pd.unique(lab))
        expressed = np.asarray(X.sum(0)).ravel() > 0
        methods = [("raw_mean", lambda: B.m_raw(X, lab, types)),
                   ("zscale_mean", lambda: B.m_zscale(X, lab, types)),
                   ("pseudobulk_cpm", lambda: B.m_pseudobulk_cpm(X, lab, types)),
                   ("cpm_mean", lambda: B.m_cpm(X, lab, types)),
                   ("lognorm_mean", lambda: B.m_lognorm(X, lab, types))]
        if counts:
            methods.append(("depth_matched", lambda: B.m_depth_matched(X, lab, types, rng)[0]))
        for name, fn in methods:
            record(rows, "cancer", f"{cohort}/{model}", name, types, fn(), expressed)


def run_atlas(rows):
    spec = importlib.util.spec_from_file_location("catlas", ROOT / "analyses" / "normal_tissues" / "02_benchmark_catlas.py")
    C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
    rng = np.random.default_rng(SEED)
    organs = sorted({p.name.split("_geneactivity_")[0] for p in C.DATA.glob("*_geneactivity_proximal.h5ad")})
    for organ in organs:
        for model in ("proximal", "enhancer"):
            path = C.DATA / f"{organ}_geneactivity_{model}.h5ad"
            if not path.exists():
                continue
            a = ad.read_h5ad(path)
            n_by = a.obs["cell_type"].value_counts()
            a = a[a.obs["cell_type"].isin(n_by.index[n_by >= C.MIN_CELLS])].copy()
            lab = a.obs["cell_type"].astype(str).values
            types = sorted(pd.unique(lab))
            if len(types) < 3:
                continue
            X = a.X.tocsr().astype(np.float32)
            counts = bool(np.allclose(X.data[:100000], np.rint(X.data[:100000])))
            expressed = np.asarray(X.sum(0)).ravel() > 0
            for name, fn in C.strategies(X, lab, types, rng, counts):
                record(rows, "atlas", f"{organ}/{model}", name, types, fn(), expressed)


def run_bmmc(rows):
    a = ad.read_h5ad(Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac")) / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad")
    lab_all = a.obs["cell_type"].astype(str).values
    vc = pd.Series(lab_all).value_counts()
    types = sorted(vc.index[vc >= 100])
    D = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64)
    genes = np.asarray(a.uns["ATAC_gene_activity_var_names"]).astype(str)
    E = D.copy(); E.data = np.expm1(E.data)
    n = np.diff(E.indptr); unit = np.minimum.reduceat(E.data, E.indptr[:-1])
    Cm = E.copy(); Cm.data = np.rint(Cm.data / np.repeat(unit, n))
    X = Cm.astype(np.float32).tocsr(); D = D.astype(np.float32).tocsr()
    gex = (a.var["feature_types"] == "GEX").values
    Xr = sp.csr_matrix(a.layers["counts"][:, gex]).astype(np.float32)
    rna_genes = a.var_names[gex].astype(str).values
    del a
    keep = np.isin(lab_all, types); lab = lab_all[keep]
    Xk, Dk, Xrk = X[keep], D[keep], Xr[keep]
    expressed = np.asarray(Xk.sum(0)).ravel() > 0
    R = B.m_cpm(Xrk, lab, types)
    det = np.asarray((Xrk > 0).mean(0)).ravel()
    srt = np.sort(R, 0); inf_all = (srt[-1] >= 2 * np.maximum(srt[-2], 1e-9)) & (srt[-1] > 0)
    rmap = {g: i for i, g in enumerate(rna_genes)}
    pairs = [(i, rmap[g]) for i, g in enumerate(genes) if g in rmap and expressed[i] and det[rmap[g]] >= 0.01]
    ai = np.array([p[0] for p in pairs]); ri = np.array([p[1] for p in pairs])
    r_arg, inf = R[:, ri].argmax(0), inf_all[ri]
    rng = np.random.default_rng(SEED)
    strats = [("raw_mean", lambda: B.m_raw(Xk, lab, types)),
              ("zscale_mean", lambda: B.m_zscale(Xk, lab, types)),
              ("lognorm_mean", lambda: B.m_lognorm(Xk, lab, types)),
              ("deposited_mean", lambda: B.type_mean(Dk, lab, types)),
              ("pseudobulk_cpm", lambda: B.m_pseudobulk_cpm(Xk, lab, types)),
              ("cpm_mean", lambda: B.m_cpm(Xk, lab, types)),
              ("depth_matched", lambda: B.m_depth_matched(Xk, lab, types, rng)[0])]
    exp_idx = np.flatnonzero(expressed); pos = {g: j for j, g in enumerate(exp_idx)}
    for name, fn in strats:
        P = fn()
        S = P[:, ai][:, inf]
        mx = S.max(0); at = S == mx[None, :]; m = at.sum(0)
        agree_first = float((S.argmax(0) == r_arg[inf]).mean())
        agree_frac = float((at[r_arg[inf], np.arange(S.shape[1])] / m).mean())

        def extra(tied, m=m, agree_first=agree_first, agree_frac=agree_frac):
            return dict(n_informative=int(inf.sum()), n_informative_tied=int((m > 1).sum()),
                        rna_agree_first=agree_first, rna_agree_fractional=agree_frac)
        record(rows, "bmmc", "bone_marrow", name, types, P, expressed, extra)


def run_survey(rows):
    sdata = B.BASE / "data" / "processed" / "geo_survey"
    rng = np.random.default_rng(SEED)
    for path in sorted(sdata.glob("*.h5ad")):
        a = ad.read_h5ad(path)
        X = AC._as_csr(a.X); lab = pd.Series(np.asarray(a.obs["label"].values, dtype=object))
        keep = lab.notna().values & (lab.astype(str).values != "nan")
        lab = lab.astype(str).values
        nn = pd.Series(lab[keep]).value_counts()
        keep &= np.isin(lab, nn.index[nn >= 100])
        X, lab = X[keep], lab[keep]
        types = sorted(pd.unique(lab))
        expressed = np.asarray(X.sum(0)).ravel() > 0
        methods = ["raw_mean", "lognorm_mean", "cpm_mean", "pseudobulk_cpm"]
        if AC._is_counts(X):
            methods.append("coverage_matched")
        for m in methods:
            _, P = AC.aggregate(X, lab, m, types=types, rng=rng)
            record(rows, "survey", path.stem, m, types, P, expressed)


def main():
    fams = sys.argv[1:] or ["cancer", "atlas", "bmmc", "survey"]
    rows = []
    prev = pd.read_csv(OUT) if OUT.exists() else None
    for fam in fams:
        log(f"== {fam}")
        {"cancer": run_cancer, "atlas": run_atlas, "bmmc": run_bmmc, "survey": run_survey}[fam](rows)
    T = pd.DataFrame(rows)
    if prev is not None:
        T = pd.concat([prev[~prev.family.isin(fams)], T], ignore_index=True)
    T["d_fractional"] = T.top_fractional - T.top_first
    T["d_untied"] = T.top_untied - T.top_first
    T["modal_changes"] = (T.top_type_fractional != T.top_type_first) | (T.top_type_untied != T.top_type_first)
    T.to_csv(OUT, index=False)
    log(f"wrote {OUT} ({len(T)} rows)")
    g = T.groupby(["family", "method"]).agg(matrices=("matrix", "nunique"), max_frac_tied=("frac_tied", "max"),
                                            max_abs_d_fractional=("d_fractional", lambda s: s.abs().max()),
                                            max_abs_d_untied=("d_untied", lambda s: s.abs().max()),
                                            modal_changes=("modal_changes", "sum"))
    print(g.to_string())
    print("\nall:", f"{len(T)} matrix-strategy pairs; max share of tied genes {T.frac_tied.max():.4%}; "
          f"max |fractional - first| {T.d_fractional.abs().max():.4%}; max |untied - first| {T.d_untied.abs().max():.4%}; "
          f"modal type changes {int(T.modal_changes.sum())}")


if __name__ == "__main__":
    main()
