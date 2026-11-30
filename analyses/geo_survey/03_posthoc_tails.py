"""
03 (POST HOC, added 2026-11-30 after the Tier B read-outs; see PLAN.md "Post hoc analyses"):
per-group median, mean and 99th percentile of per-cell coverage in every survey matrix, for the
coverage used by the read-outs (fragments in Tier A, total deposited counts in Tier B) and, where
the depositors reported it, their own per-cell fragment count. Groups as in 02 (>= MIN_CELLS).

Run:  python 03_posthoc_tails.py
Out:  survey_tails_posthoc.csv
"""
import os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get("SCRNA_ATAC_BASE", "/mnt/10t/scrna_atac")) / "data" / "processed" / "geo_survey"
MIN_CELLS = 100
rows = []
for p in sorted(DATA.glob("*.h5ad")):
    o = ad.read_h5ad(p, backed="r").obs
    n = o.label.astype(str).value_counts(); o = o[o.label.astype(str).isin(n.index[n >= MIN_CELLS])]
    for col in ["coverage"] + (["coverage_fragments"] if "coverage_fragments" in o else []):
        for lab, x in o.groupby(o.label.astype(str))[col]:
            x = x.astype(float).values
            rows.append(dict(matrix=p.stem, source=col, label=lab, n_cells=len(x), median=float(np.median(x)),
                             mean=float(x.mean()), p99=float(np.percentile(x, 99)), max=float(x.max())))
T = pd.DataFrame(rows); T["mean_over_median"] = T["mean"] / T["median"]
T.to_csv(HERE / "survey_tails_posthoc.csv", index=False)
print(T.groupby(["matrix", "source"]).mean_over_median.max().round(2).to_string())
