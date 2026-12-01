"""
aggregation_checks: two checks for cell-type-level profiles built from a single-cell matrix
(gene activity, peak or gene counts), as described in the accompanying article.

When cells are averaged into one profile per cell type, the scale of the average decides how
much of the per-cell coverage (fragments, library size) is carried into the profile. The two
checks need only the matrix, its cell labels and, for the second, a marker panel:

  check 1  top share: of the genes with any signal, the share whose maximum over cell types
           falls in the single type that holds the most maxima (the modal-argmax type), read
           against the uniform share 1/k for k types and against where that type ranks in
           per-cell coverage, by median and by mean. Coverage can be heavy-tailed, and an
           unnormalized mean scales with the mean coverage of a type, not its median.
  check 2  marker panel: how many markers have their maximum in their own cell type, against
           a permutation null in which the markers' argmax types are shuffled (one-sided,
           p = (1 + k) / (B + 1)).

Both are reported for the aggregation you use and for linear-scale normalized references
(CP10K mean, pooled CPM), so the difference shows how much of the pattern follows coverage.
Aggregations: raw_mean, lognorm_mean, cpm_mean, pseudobulk_cpm, coverage_matched (default) and
zscale_mean (on request; slow).
A coverage-matched control (binomial thinning to the lowest median coverage, then the raw mean)
is added for integer counts. The checks are descriptive: a type can genuinely hold many maxima.

Python
    from aggregation_checks import run_checks
    rep = run_checks(X, labels, genes=genes, markers={"CD3E": "T cell", "MS4A1": "B cell"},
                     coverage=n_fragments)               # coverage optional (default: row sums)
    print(rep.summary()); rep.table; rep.coverage; rep.markers

    rep = checks_from_anndata(adata, "cell_type", coverage_key="n_fragment", markers=panel)

Command line (needs anndata)
    python aggregation_checks.py matrix.h5ad --labels cell_type [--coverage n_fragment]
           [--markers markers.csv] [--layer counts] [--min-cells 100] [--out prefix]

markers.csv has columns gene,target; a target may list several types separated by "|".
The aggregation functions are those of tools/benchmark_aggregation.py, so the numbers match
the article's tables.
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

__version__ = "1.0"
METHODS = ("raw_mean", "lognorm_mean", "cpm_mean", "pseudobulk_cpm", "coverage_matched")
REFERENCE = "cpm_mean"
LABEL = {"raw_mean": "raw mean", "lognorm_mean": "log-normalized mean", "cpm_mean": "CP10K mean",
         "pseudobulk_cpm": "pooled CPM", "coverage_matched": "coverage-matched control", "zscale_mean": "z-scaled mean"}


# ---------------------------------------------------------------- aggregation (as in benchmark_aggregation.py)
def _type_mean(M, lab, types):
    return np.vstack([np.asarray(M[lab == t].mean(0)).ravel() for t in types])


def _percell_scale(X, target=1e4):
    tot = np.asarray(X.sum(1)).ravel().astype(np.float64)
    tot[tot == 0] = 1.0
    return sp.diags((target / tot).astype(np.float32)) @ X


def aggregate(X, labels, method, types=None, rng=None):
    """One profile per cell type: returns (types, P) with P of shape (k, genes)."""
    X = _as_csr(X); lab = np.asarray(labels).astype(str)
    types = sorted(pd.unique(lab)) if types is None else list(types)
    if method == "raw_mean":
        return types, _type_mean(X, lab, types)
    if method == "cpm_mean":
        return types, _type_mean(_percell_scale(X), lab, types)
    if method == "lognorm_mean":
        Xn = _percell_scale(X).tocsr(); Xn.data = np.log1p(Xn.data)
        return types, _type_mean(Xn, lab, types)
    if method == "zscale_mean":   # scanpy.pp.scale(max_value=10) per gene, then the mean (slow: dense blocks)
        n, g = X.shape
        masks = [(lab == t) for t in types]
        out = np.zeros((len(types), g), dtype=np.float64)
        Xc = X.tocsc()
        for j in range(0, g, 2000):
            D = Xc[:, j:j + 2000].toarray().astype(np.float64)
            mu = D.mean(0); sd = D.std(0, ddof=1); sd[sd == 0] = 1.0
            D = (D - mu) / sd; D[D > 10.0] = 10.0
            for i, m in enumerate(masks):
                out[i, j:j + 2000] = D[m].mean(0)
        return types, out
    if method == "pseudobulk_cpm":
        S = np.vstack([np.asarray(X[lab == t].sum(0)).ravel() for t in types]).astype(np.float64)
        return types, S / S.sum(1, keepdims=True) * 1e6
    if method == "coverage_matched":
        if not _is_counts(X):
            raise ValueError("coverage_matched needs integer counts")
        rng = np.random.default_rng(42) if rng is None else rng
        tot = np.asarray(X.sum(1)).ravel().astype(np.float64)
        target = min(np.median(tot[lab == t]) for t in types)
        p = np.minimum(1.0, target / np.maximum(tot, 1.0))
        Xd = X.tocsr(copy=True)
        Xd.data = rng.binomial(np.rint(Xd.data).astype(np.int64), np.repeat(p, np.diff(Xd.indptr))).astype(np.float32)
        Xd.eliminate_zeros()
        return types, _type_mean(Xd, lab, types)
    raise ValueError(f"unknown method {method!r}; choose from {METHODS + ('zscale_mean',)}")


def _as_csr(X):
    X = (X if sp.issparse(X) else sp.csr_matrix(np.asarray(X))).tocsr().astype(np.float32)
    if X.nnz and X.data.min() < 0:
        raise ValueError("the matrix has negative values: give counts or non-negative scores, not a scaled matrix")
    return X


def _is_counts(X):
    d = X.data[:100000]
    return bool(d.size == 0 or np.allclose(d, np.rint(d)))


# ---------------------------------------------------------------- the two checks
def top_share(P, expressed):
    """Share of the expressed genes whose maximum over types falls in each type."""
    arg = P[:, expressed].argmax(0)
    return np.bincount(arg, minlength=P.shape[0]) / arg.size


def marker_check(P, types, genes, markers, rng=None, n_perm=10_000):
    """Markers whose maximum falls in their own type, with a permutation null.
    markers: {gene: type or "typeA|typeB" or iterable of types}. Returns (summary dict, per-marker table)."""
    rng = np.random.default_rng(42) if rng is None else rng
    gidx = {g: i for i, g in enumerate(map(str, genes))}
    tset = set(types)
    panel = []
    for g, tg in markers.items():
        tg = tg.split("|") if isinstance(tg, str) else list(tg)
        tg = [t for t in tg if t in tset]
        if str(g) in gidx and tg:
            panel.append((str(g), tuple(tg)))
    if not panel:
        return dict(markers_correct=np.nan, markers_total=0, null_mean=np.nan, perm_p=np.nan), pd.DataFrame()
    argm = np.array([types[int(P[:, gidx[g]].argmax())] for g, _ in panel])
    single = all(len(t) == 1 for _, t in panel)
    if single:   # identical to the article's estimator
        tgt = np.array([t[0] for _, t in panel])
        hit = lambda a: (a == tgt)
    else:
        tgts = [set(t) for _, t in panel]
        hit = lambda a: np.array([x in s for x, s in zip(a, tgts)])
    correct = hit(argm); obs = int(correct.sum())
    null = np.array([hit(rng.permutation(argm)).sum() for _ in range(n_perm)])
    p = (1.0 + float((null >= obs).sum())) / (n_perm + 1.0)
    tab = pd.DataFrame(dict(gene=[g for g, _ in panel], target=["|".join(t) for _, t in panel],
                            argmax_type=argm, correct=correct.astype(int)))
    return dict(markers_correct=obs, markers_total=len(panel), null_mean=float(null.mean()), perm_p=p), tab


@dataclass
class ChecksReport:
    table: pd.DataFrame                    # one row per aggregation
    coverage: pd.DataFrame                 # one row per cell type
    markers: pd.DataFrame = field(default_factory=pd.DataFrame)   # one row per aggregation x marker
    info: dict = field(default_factory=dict)

    def summary(self) -> str:
        T, C, i = self.table, self.coverage, self.info
        k = len(C)
        out = [f"Aggregation checks: {i['n_cells']:,} cells, {k} cell types, {i['n_expressed']:,} genes with signal; "
               f"coverage = {i['coverage_source']}",
               f"Coverage spread between types: {i['spread_median']:.2f}-fold on medians, {i['spread_mean']:.2f}-fold on means "
               f"(highest: {i['deepest_by_median']} by median, {i['deepest_by_mean']} by mean)",
               "",
               f"  {'aggregation':26} {'top share':>9}  {'x 1/k':>6}  {'modal type':24} {'coverage rank med/mean':>22}"
               + ("   markers   perm p" if "markers_correct" in T and T.markers_total.max() > 0 else "")]
        for r in T.itertuples():
            line = (f"  {LABEL.get(r.method, r.method):26} {r.top_share * 100:8.1f}%  {r.top_share * k:6.2f}  {str(r.top_type)[:24]:24} "
                    f"{r.top_rank_by_median:>11d} / {r.top_rank_by_mean:<8d}")
            if "markers_correct" in T and T.markers_total.max() > 0:
                line += f"  {int(r.markers_correct):3d}/{int(r.markers_total):<3d}  {r.perm_p:.2g}"
            out.append(line)
        if REFERENCE in set(T.method):
            ref = T.set_index("method").loc[REFERENCE]
            out += ["", f"Relative to the {LABEL[REFERENCE]} (linear-scale reference):"]
            for r in T.itertuples():
                if r.method == REFERENCE:
                    continue
                where = [w for w, rank in (("median", r.top_rank_by_median), ("mean", r.top_rank_by_mean)) if rank == 1]
                cov = (f"its modal type is the highest-coverage type by {' and '.join(where)}" if where
                       else "its modal type is not the highest-coverage type")
                out.append(f"  {LABEL.get(r.method, r.method)}: top share {r.top_share / ref.top_share:.2f} times the reference; {cov}")
            out += ["", "A top share well above the linear-scale references, held by the highest-coverage type, indicates that",
                    "the profiles carry per-cell coverage; compare per-gene results on the linear scale before interpreting them."]
        for note in i.get("notes", []):
            out.append(f"Note: {note}")
        return "\n".join(out)


def run_checks(X, labels, genes=None, markers=None, coverage=None, methods=METHODS, min_cells=0,
               n_perm=10_000, seed=42):
    """Run both checks for each aggregation in `methods`.

    X        cells x genes, counts or non-negative scores (sparse or dense; not a scaled matrix)
    labels   cell-type label per cell (missing labels are dropped)
    genes    gene names (needed for markers)
    markers  {gene: type | "typeA|typeB"} (optional)
    coverage per-cell coverage, e.g. fragments per cell (default: row sums of X)
    """
    rng = np.random.default_rng(seed)
    X = _as_csr(X)
    lab = pd.Series(np.asarray(labels, dtype=object))
    notes = []
    keep = lab.notna().values & (lab.astype(str).values != "nan")
    if coverage is None:
        cov = np.asarray(X.sum(1)).ravel().astype(float); cov_src = "row sums of the matrix"
        notes.append("coverage is the row sum of the matrix; pass fragments per cell where available")
    else:
        cov = np.asarray(coverage, dtype=float); cov_src = "as given"
        if cov.shape[0] != X.shape[0]:
            raise ValueError("coverage must have one value per cell")
    lab = lab.astype(str).values
    if min_cells:
        n = pd.Series(lab[keep]).value_counts()
        keep &= np.isin(lab, n.index[n >= min_cells])
    X, lab, cov = X[keep], lab[keep], cov[keep]
    types = sorted(pd.unique(lab))
    if len(types) < 2:
        raise ValueError("need at least two cell types")
    expressed = np.asarray(X.sum(0)).ravel() > 0
    if np.isnan(cov).any():
        notes.append(f"coverage missing for {int(np.isnan(cov).sum()):,} cells; medians and means use the others")
    med = np.array([np.nanmedian(cov[lab == t]) for t in types]); mean = np.array([np.nanmean(cov[lab == t]) for t in types])
    rank_med = pd.Series(-med).rank(method="min").astype(int).values
    rank_mean = pd.Series(-mean).rank(method="min").astype(int).values
    C = pd.DataFrame(dict(cell_type=types, n_cells=[int((lab == t).sum()) for t in types], median_coverage=med,
                          mean_coverage=mean, rank_by_median=rank_med, rank_by_mean=rank_mean))
    methods = list(methods)
    if "coverage_matched" in methods and not _is_counts(X):
        methods.remove("coverage_matched"); notes.append("coverage-matched control skipped: the matrix is not integer counts")
    rows, mtabs = [], []
    for m in methods:
        _, P = aggregate(X, lab, m, types=types, rng=rng)
        share = top_share(P, expressed); top = int(share.argmax())
        rho = spearmanr(med, share)[0] if len(types) > 2 else np.nan
        row = dict(method=m, top_share=float(share[top]), uniform_share=1 / len(types), top_type=types[top],
                   top_rank_by_median=int(rank_med[top]), top_rank_by_mean=int(rank_mean[top]),
                   rho_median_coverage_share=float(rho))
        if markers:
            s, tab = marker_check(P, types, genes if genes is not None else [], markers, rng=rng, n_perm=n_perm)
            row.update(s)
            if len(tab):
                mtabs.append(tab.assign(method=m))
        rows.append(row)
    info = dict(n_cells=int(X.shape[0]), n_expressed=int(expressed.sum()), coverage_source=cov_src,
                spread_median=float(med.max() / med.min()) if med.min() > 0 else np.inf,
                spread_mean=float(mean.max() / mean.min()) if mean.min() > 0 else np.inf,
                deepest_by_median=types[int(med.argmax())], deepest_by_mean=types[int(mean.argmax())], notes=notes)
    if markers and not mtabs:
        notes.append("no marker gene was found in the matrix with a target among the cell types")
    return ChecksReport(pd.DataFrame(rows), C, pd.concat(mtabs, ignore_index=True) if mtabs else pd.DataFrame(), info)


def checks_from_anndata(adata, label_key, layer=None, coverage_key=None, markers=None, **kw):
    X = adata.layers[layer] if layer else adata.X
    cov = adata.obs[coverage_key].values if coverage_key else None
    rep = run_checks(X, adata.obs[label_key].values, genes=adata.var_names.astype(str).values,
                     markers=markers, coverage=cov, **kw)
    if coverage_key:
        rep.info["coverage_source"] = f"obs['{coverage_key}']"
    return rep


def read_markers(path):
    M = pd.read_csv(path)
    if not {"gene", "target"} <= set(M.columns):
        raise ValueError("the marker file needs columns gene,target")
    out = {}
    for g, t in zip(M.gene.astype(str), M.target.astype(str)):
        out[g] = "|".join(filter(None, [out.get(g, ""), t])) if g in out else t
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Two checks for cell-type-level aggregation of a single-cell matrix.")
    ap.add_argument("h5ad"); ap.add_argument("--labels", required=True, help="obs column with cell-type labels")
    ap.add_argument("--coverage", help="obs column with per-cell coverage, e.g. fragments (default: row sums)")
    ap.add_argument("--layer", help="layer with counts or non-negative scores (default: X)")
    ap.add_argument("--markers", help="CSV with columns gene,target")
    ap.add_argument("--min-cells", type=int, default=0, help="drop types with fewer cells (default 0)")
    ap.add_argument("--methods", default=",".join(METHODS))
    ap.add_argument("--n-perm", type=int, default=10_000); ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", help="prefix for CSV outputs")
    a = ap.parse_args(argv)
    import anndata
    ad = anndata.read_h5ad(a.h5ad)
    rep = checks_from_anndata(ad, a.labels, layer=a.layer, coverage_key=a.coverage,
                              markers=read_markers(a.markers) if a.markers else None,
                              methods=a.methods.split(","), min_cells=a.min_cells, n_perm=a.n_perm, seed=a.seed)
    print(rep.summary())
    if a.out:
        rep.table.to_csv(f"{a.out}_checks.csv", index=False); rep.coverage.to_csv(f"{a.out}_coverage_by_type.csv", index=False)
        if len(rep.markers):
            rep.markers.to_csv(f"{a.out}_markers.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
