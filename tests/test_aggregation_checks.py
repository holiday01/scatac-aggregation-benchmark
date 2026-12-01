"""Synthetic tests for tools/aggregation_checks.py.
Run:  python tests/test_aggregation_checks.py      (or: pytest tests/)"""
import sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import aggregation_checks as AC  # noqa: E402


def make(depth=(1000, 1000, 5000), n=300, g=2000, seed=0, tail=None):
    """Three types A, B, C with the same gene fractions except 20 markers each (8-fold);
    per-cell coverage gamma-distributed around `depth`. tail=(type, n_cells, factor) multiplies
    the coverage of a few cells of one type."""
    rng = np.random.default_rng(seed)
    base = rng.dirichlet(np.full(g, 0.5))
    blocks, labs, cov = [], [], []
    for k, (t, d) in enumerate(zip("ABC", depth)):
        f = base.copy(); f[k * 20:(k + 1) * 20] *= 8; f /= f.sum()
        c = rng.gamma(20, d / 20, size=n)
        if tail and tail[0] == t:
            c[:tail[1]] *= tail[2]
        blocks.append(rng.poisson(f[None, :] * c[:, None])); labs += [t] * n; cov.append(c)
    X = sp.csr_matrix(np.vstack(blocks).astype(np.float32))
    genes = np.array([f"g{i}" for i in range(g)])
    markers = {f"g{k * 20 + j}": t for k, t in enumerate("ABC") for j in range(5)}
    return X, np.array(labs), genes, markers, np.concatenate(cov)


def test_raw_mean_follows_coverage():
    X, lab, genes, markers, _ = make()
    rep = AC.run_checks(X, lab, genes=genes, markers=markers, n_perm=2000)
    T = rep.table.set_index("method")
    assert T.loc["raw_mean", "top_type"] == "C" and T.loc["raw_mean", "top_share"] > 0.9
    assert T.loc["raw_mean", "top_rank_by_median"] == 1 and T.loc["raw_mean", "top_rank_by_mean"] == 1
    for m in ("cpm_mean", "pseudobulk_cpm", "coverage_matched"):
        assert T.loc[m, "top_share"] < 0.5, (m, T.loc[m, "top_share"])
    assert T.loc["cpm_mean", "markers_correct"] == 15 and T.loc["cpm_mean", "perm_p"] < 0.01
    assert "highest-coverage type by median and mean" in rep.summary()


def test_equal_coverage_gives_similar_shares():
    X, lab, *_ = make(depth=(2000, 2000, 2000))
    T = AC.run_checks(X, lab, methods=("raw_mean", "cpm_mean")).table.set_index("method")
    assert abs(T.loc["raw_mean", "top_share"] - T.loc["cpm_mean", "top_share"]) < 0.1


def test_heavy_tail_moves_the_mean_not_the_median():
    # A has the same median coverage as B, but 3 % of its cells carry 40 times more
    X, lab, genes, _, cov = make(depth=(1000, 1000, 1500), tail=("A", 9, 40))
    rep = AC.run_checks(X, lab, coverage=cov, methods=("raw_mean", "cpm_mean"))
    T = rep.table.set_index("method")
    assert T.loc["raw_mean", "top_type"] == "A"
    assert T.loc["raw_mean", "top_rank_by_mean"] == 1 and T.loc["raw_mean", "top_rank_by_median"] > 1
    assert rep.info["deepest_by_median"] == "C" and rep.info["deepest_by_mean"] == "A"


def test_multi_target_markers_and_unknown_genes():
    X, lab, genes, _, _ = make()
    rep = AC.run_checks(X, lab, genes=genes, markers={"g0": "A|B", "g25": ["A", "B"], "nope": "A", "g45": "Z"},
                        methods=("cpm_mean",), n_perm=500)
    r = rep.table.iloc[0]
    assert r.markers_total == 2 and r.markers_correct == 2      # unknown gene and unknown type dropped
    assert set(rep.markers.target) == {"A|B"}


def test_inputs():
    X, lab, *_ = make(n=150)
    try:
        AC.run_checks(-X, lab); raise AssertionError("negative values accepted")
    except ValueError:
        pass
    rep = AC.run_checks(X * 0.5, lab, methods=("raw_mean", "cpm_mean", "coverage_matched"))
    assert "coverage_matched" not in set(rep.table.method) and any("not integer" in n for n in rep.info["notes"])
    lab2 = lab.astype(object); lab2[:140] = None                 # 10 cells of A left
    rep = AC.run_checks(X, lab2, min_cells=100, methods=("raw_mean",))
    assert list(rep.coverage.cell_type) == ["B", "C"]
    dense = AC.run_checks(X.toarray(), lab, methods=("cpm_mean",)).table.top_share.iloc[0]
    assert dense == AC.run_checks(X, lab, methods=("cpm_mean",)).table.top_share.iloc[0]


def test_command_line():
    try:
        import anndata
    except ImportError:
        return
    X, lab, genes, markers, cov = make(n=150)
    a = anndata.AnnData(X=X, obs=pd.DataFrame(dict(cell_type=lab, n_fragment=cov), index=[f"c{i}" for i in range(len(lab))]),
                        var=pd.DataFrame(index=genes))
    with tempfile.TemporaryDirectory() as d:
        a.write_h5ad(f"{d}/m.h5ad")
        pd.DataFrame(dict(gene=list(markers), target=list(markers.values()))).to_csv(f"{d}/markers.csv", index=False)
        assert AC.main([f"{d}/m.h5ad", "--labels", "cell_type", "--coverage", "n_fragment", "--markers", f"{d}/markers.csv",
                        "--n-perm", "200", "--out", f"{d}/r"]) == 0
        t = pd.read_csv(f"{d}/r_checks.csv")
        assert set(t.method) == set(AC.METHODS) and (Path(d) / "r_markers.csv").exists()


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t(); print("ok", t.__name__)
    print(f"{len(tests)} tests passed")
