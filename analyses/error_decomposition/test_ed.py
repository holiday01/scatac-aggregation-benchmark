"""Synthetic checks, run before any dev data are read."""
from edlib import *
from decompose import strat_idx


def toy(n=200, G=60, seed=0):
    rng = np.random.default_rng(seed); lab = np.array(["A"] * n + ["B"] * n + ["C"] * n); P = np.full((3, G), 1.0); P[0, :10] = 5; P[1, 10:20] = 5; P[2, 20:30] = 5
    dep = rng.lognormal(np.log([2000, 4000, 8000])[np.repeat([0, 1, 2], n)], .3); X = rng.poisson(P[np.repeat([0, 1, 2], n)] * dep[:, None] / 1e4)
    return Data("toy", sp.csr_matrix(X.astype(np.float32)), X.sum(1), np.array([f"g{i}" for i in range(G)]), lab, dep, panel={"g1": {"A"}, "g12": {"B"}, "g25": {"C"}, "g40": {"A"}}), P


def test_profiles():
    d, P = toy(); X = d.X.toarray(); q, n = d.profiles(np.arange(len(d.lab))); m = d.lab == "B"
    assert np.allclose(q["raw_mean"][1], X[m].mean(0), atol=1e-4)
    assert np.allclose(q["cpm_mean"][1], (X[m] / d.r[m][:, None] * 1e4).mean(0), atol=1e-2)
    assert np.allclose(q["pseudobulk_cpm"][1], X[m].sum(0) / d.r[m].sum() * 1e6, rtol=1e-4)
    sub = np.where(d.lab == "A")[0][:50]; q2, n2 = d.profiles(sub); assert np.allclose(q2["raw_mean"][0], X[sub].mean(0), atol=1e-4) and n2[0] == 50


def test_subsample():
    d, _ = toy(); i = strat_idx(d, .1, np.random.default_rng(0)); assert sorted(np.bincount(d.li[i])) == [20, 20, 20]
    assert len(strat_idx(d, 1.0, np.random.default_rng(0))) == 600


def test_marker_items():
    d, P = toy(); q, _ = d.profiles(np.arange(600)); keep, it = marker_items(q["cpm_mean"], d); assert keep == ["g1", "g12", "g25", "g40"] and it[:3].all()


def test_two_way():
    rng = np.random.default_rng(1); a = np.repeat(np.arange(6), 4); b = np.tile(np.arange(4), 6); Y = np.stack([a * 2.0 + b * .1 + rng.normal(0, .01, 24), b * 2.0 + rng.normal(0, .01, 24), rng.normal(0, 1, 24)], 1)
    ft, fd, fr = two_way(Y, a, b); assert ft[0] > .95 and fd[1] > .95 and fr[2] > .3, (ft, fd, fr)


def test_half_diff():
    rng = np.random.default_rng(2); items = {t: (rng.random(200) < p).astype(float) for t, p in enumerate((.4, .5, .6, .7))}
    e, lo, hi, l, h = half_diff(items, np.array([1, 2, 3, 4.]), rng); assert abs(e - .2) < .08 and lo > 0 and l == [0, 1] and h == [2, 3]


def test_mcfadden():
    rng = np.random.default_rng(3); X = rng.normal(size=(800, 3)); y = (rng.random(800) < 1 / (1 + np.exp(-(X[:, 0] * 1.5)))).astype(int); m, n = mcfadden_cv(X, y); r = mcfadden_r2(m, n, rng); assert r[0] > .2 and r[1] > .1
    yn = rng.integers(0, 2, 800); m, n = mcfadden_cv(X, yn); assert mcfadden_r2(m, n) < .02


def test_boot():
    rng = np.random.default_rng(4); c = rng.random(500); g = boot_mean_diff(c, c - .1, rng); assert abs(g[0] - .1) < 1e-9


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k, flush=True)
