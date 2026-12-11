"""Synthetic checks of the fitting code, run before any dev data are read."""
from common import *


def test_global_alpha():
    rng = np.random.default_rng(0); d = rng.lognormal(8, .6, 4000)
    for a in (0.6, 0.8, 1.0):
        r = rng.poisson(3 * d ** a)
        assert abs(global_alpha(d, r) - a) < 0.03, (a, global_alpha(d, r))


def test_poisson_loglin_recovers_alpha():
    rng = np.random.default_rng(1); n = np.full(10, 300); x = np.log(np.geomspace(500, 8000, 10))
    al = np.r_[np.full(300, 0.7), np.full(300, 1.0), np.full(300, 0.3)]
    a = np.full(900, np.log(0.2)); mu = n[:, None] * np.exp(a + (x - x.mean())[:, None] * al)
    Y = rng.poisson(mu)
    est = poisson_loglin(Y, n, x)
    for v in (0.7, 1.0, 0.3): assert abs(np.median(est[al == v]) - v) < 0.03, (v, np.median(est[al == v]))


def test_gene_alpha_cells():
    rng = np.random.default_rng(2); d = rng.lognormal(8, .6, 2000); p = rng.dirichlet(np.full(50, 2.0))
    lam = (p[None] * (d[:, None] / 10) ** 0.75 * 10)
    X = sp.csr_matrix(rng.poisson(lam).astype(np.float32))
    ga = gene_alpha(X, d, np.arange(50)); assert abs(np.median(ga) - 0.75) < 0.05, np.median(ga)


def test_thin_csr():
    from importlib import import_module
    thin = import_module("01b_thinning").thin_csr
    rng = np.random.default_rng(3); F = sp.random(50, 5000, density=.05, format="csr", random_state=0)
    T = thin(F, .3, rng); assert T.shape == F.shape and abs(T.nnz / F.nnz - .3) < .03
    assert (T.indptr[1:] - T.indptr[:-1] <= F.indptr[1:] - F.indptr[:-1]).all()
    assert thin(F, 1.0, rng).nnz == F.nnz


def test_estimators_and_calibration():
    # counts ~ depth^0.7 per cell; calibrated with the true alpha returns the relative profile order
    rng = np.random.default_rng(4); G = 200; P = rng.dirichlet(np.full(G, .5), size=3)
    X, lab, dep = [], [], []
    for t, md in enumerate((500, 2000, 8000)):
        d = rng.lognormal(np.log(md), .3, 400); dep.append(d); lab += [str(t)] * 400
        X.append(rng.poisson(P[t][None] * 40 * d[:, None] ** .7))
    X = sp.csr_matrix(np.vstack(X).astype(np.float32)); lab = np.array(lab); dep = np.concatenate(dep)
    E = estimators(X, lab, ["0", "1", "2"], dep, 0.7)
    cal = E["calibrated"] / E["calibrated"].sum(1, keepdims=True)
    assert np.abs(cal - P).max() < .01, np.abs(cal - P).max()
    cp = E["cpm_mean"] / E["cpm_mean"].sum(1, keepdims=True); assert np.abs(cp - P).max() < .01


if __name__ == "__main__":
    import sys
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k, flush=True)
