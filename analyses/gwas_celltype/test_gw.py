"""Synthetic checks; no GWAS data and no bone-marrow data are read."""
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import fisher_exact
import gwlib as L

rng = np.random.default_rng(1)


def toy(n_types=4, n_per=300, G=2000, cov=(1, 1, 1, 1), plant=None, plant_type=2, fold=4.0):
    base = rng.gamma(0.5, 1.0, size=G); lab, rows = [], []
    for t in range(n_types):
        mu = np.tile(base, (n_per, 1)) * 0.05 * cov[t] * rng.lognormal(0, 0.3, size=(n_per, 1))
        if plant is not None and t == plant_type: mu[:, plant] *= fold
        rows.append(rng.poisson(mu)); lab += [f"T{t}"] * n_per
    return sp.csr_matrix(np.vstack(rows).astype(np.float32)), np.array(lab)


def test_identity():
    X, lab = toy(cov=(1, 3, 1, 0.5)); types = sorted(set(lab)); P = L.profiles(X, lab, types)
    r = np.asarray(X.sum(1)).ravel(); mrs = np.array([r[lab == t].mean() for t in types])
    assert np.allclose(P["raw_mean"], P["pseudobulk_cpm"] * mrs[:, None] / 1e6, rtol=1e-5, atol=1e-8)


def test_fisher():
    for a, n_set, n_top, N in [(5, 40, 100, 1000), (0, 10, 50, 500), (30, 60, 200, 2000)]:
        p = L.fisher_greater(a, n_set, n_top, N)
        q = fisher_exact([[a, n_set - a], [n_top - a, N - n_set - n_top + a]], alternative="greater")[1]
        assert abs(p - q) < 1e-10, (p, q)


def test_bh():
    p = np.array([0.01, 0.04, 0.03, 0.2]); q = L.bh(p)
    assert np.allclose(q, [0.04, 0.16 / 3, 0.16 / 3, 0.2])
    try:
        from statsmodels.stats.multitest import multipletests
        assert np.allclose(q, multipletests(p, method="fdr_bh")[1])
    except ImportError:
        pass


def test_planted():
    G = 2000; plant = rng.choice(G, 150, replace=False)
    X, lab = toy(G=G, plant=plant); types = sorted(set(lab)); P = L.profiles(X, lab, types)
    gm = np.zeros(G, bool); gm[plant[:100]] = True
    for s in ["raw_mean", "cpm_mean", "pseudobulk_cpm", "lognorm_mean"]:
        PU = P[s]; r = L.eval_group(PU, L.top_sets(PU), L.zrows(PU), types, gm, {"T2"})
        assert r["a1_top"] == "T2" and r["a1_correct"] and r["a2_top"] == "T2", (s, r)


def test_coverage_pull():
    G = 2000; X, lab = toy(G=G, cov=(5, 1, 1, 1)); types = sorted(set(lab)); P = L.profiles(X, lab, types)
    gm = np.zeros(G, bool); gm[rng.choice(G, 100, replace=False)] = True
    raw = L.eval_group(P["raw_mean"], L.top_sets(P["raw_mean"]), L.zrows(P["raw_mean"]), types, gm, set())
    assert raw["a2_top"] == "T0"  # heatmap reading follows coverage under the raw mean
    cp = L.eval_group(P["cpm_mean"], L.top_sets(P["cpm_mean"]), L.zrows(P["cpm_mean"]), types, gm, set())
    assert cp["a1_q"] >= L.FDR  # no type is enriched for a random set after normalization


def test_genes():
    df = pd.DataFrame(dict(accession=["a"] * 5, trait=["Monocyte count"] * 5, pubmed_id="1",
                           p_value=["1e-9", "1e-7", "1e-10", "1e-12", "1e-20"],
                           locations=["1:100", "1:200", "6:30000000", "2:5", "3:5"],
                           mapped_genes=["A;B", "C", "HLA", "D", "E"], multi_snp=["False"] * 4 + ["True"],
                           interaction=["False"] * 5, rsids=""))
    assert L.assoc_genes(df) == {"A", "B", "D"}


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"): f(); print("ok", k)
