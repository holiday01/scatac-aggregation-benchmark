#!/usr/bin/env python3
"""
Bone-marrow count recovery: is any cell recovered at a fraction of its counts? (post hoc, 2026-12-11)

The deposited matrix holds log(1 + s x/d). Dividing exp(v) - 1 by each cell's smallest non-zero value
returns x / x_min, which equals x only if the cell holds at least one gene with a count of one. A cell
whose smallest count was 2 or 3 would be recovered at one half or one third of its counts. The matrix
alone cannot reveal this (x_min cancels in s x/d), so the recovered row sum is compared with the
deposited ATAC fragment count, which is independent of the gene-activity matrix: such cells would form
a separate group at about one half or one third of the common ratio. The CP10K and log-normalized means
do not depend on x_min; the raw mean, pooled CPM and the thinning control do.

Run:  python analyses/count_recovery/check.py   (writes count_recovery_hist.csv and count_recovery_summary.csv here)
"""
import os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

HERE = Path(__file__).resolve().parent
a = ad.read_h5ad(Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac")) / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad", backed="r")
frag = a.obs["ATAC_atac_fragments"].values.astype(float)
E = sp.csr_matrix(a.obsm["ATAC_gene_activity"]).astype(np.float64); E.data = np.expm1(E.data)
n = np.diff(E.indptr); unit = np.minimum.reduceat(E.data, E.indptr[:-1])
rs = np.add.reduceat(np.rint(E.data / np.repeat(unit, n)), E.indptr[:-1])
z = np.log2(rs / frag); z = z - np.median(z)          # log2 of each cell's ratio relative to the median ratio
edges = np.round(np.arange(-2.0, 0.81, 0.1), 2)
h, _ = np.histogram(z, bins=edges)
H = pd.DataFrame(dict(lo=edges[:-1], hi=edges[1:], cells=h))
H.to_csv(HERE / "count_recovery_hist.csv", index=False)
win = lambda c, w=0.15: int((np.abs(z - c) < w).sum())
S = pd.DataFrame([dict(cells=len(z), r_rowsum_fragments=float(np.corrcoef(rs, frag)[0, 1]),
                       cells_within_0_25_of_median=int((np.abs(z) < 0.25).sum()),
                       cells_near_one_half=win(-1.0), cells_near_one_third=win(-np.log2(3)),
                       cells_between=win(-0.7), cells_below_half_band=win(-1.3))])
S.to_csv(HERE / "count_recovery_summary.csv", index=False)
print(S.T.to_string()); print(H.to_string(index=False))
