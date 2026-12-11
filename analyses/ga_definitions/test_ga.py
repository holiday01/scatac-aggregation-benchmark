"""Synthetic checks run before any data are read."""
from galib import *


def test_parse():
    c, s, e = parse_peaks(["chr1:100-200", "chr2-300-400"]); assert list(c) == ["chr1", "chr2"] and s.tolist() == [100, 300] and e.tolist() == [200, 400]


def test_windows():
    G = pd.DataFrame(dict(chrom=["chr1", "chr1"], start=[1000, 5000], end=[2000, 6000], strand=["+", "-"], gene=["a", "b"])); G["tss"] = np.where(G.strand == "+", G.start, G.end)
    lo, hi = windows(G, "G0"); assert lo.tolist() == [-1000, 5000] and hi.tolist() == [2000, 8000]
    lo, hi = windows(G, "G2"); assert lo.tolist() == [0, 5000] and hi.tolist() == [2000, 7000]
    lo, hi = windows(G, "G3"); assert lo.tolist() == [1000, 5000] and hi.tolist() == [2000, 6000]


def test_peak_gene_matrix():
    G = pd.DataFrame(dict(chrom=["chr1", "chr2"], start=[1000, 1000], end=[2000, 2000], strand=["+", "+"], gene=["a", "b"])); G["tss"] = G.start
    c, s, e = parse_peaks(["chr1:500-700", "chr1:2100-2500", "chr2:1500-1600", "chr1:900000-900100"])
    W = peak_gene_matrix(c, s, e, G, "G0").toarray(); assert W[0, 0] == 1 and W[1, 0] == 0 and W[2, 1] == 1 and W[3].sum() == 0
    W1 = peak_gene_matrix(c, s, e, G, "G1").toarray(); assert 0 < W1[1, 0] < 1 and W1[2, 1] == 1 and W1[3].sum() == 0
    assert peak_gene_matrix(c, s, e, G, "G2").toarray()[0, 0] == 1


def test_split_ok():
    from evaluate import Multi  # noqa: F401  (import check only)


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"): v(); print("ok", k, flush=True)
