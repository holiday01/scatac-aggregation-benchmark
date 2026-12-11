"""Figures from results/*.csv (no decisions)."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from edlib import *
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": "#52514e",
                     "xtick.color": "#52514e", "ytick.color": "#52514e", "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
COL = {"raw_mean": "#898781", "cpm_mean": "#2a78d6", "pseudobulk_cpm": "#eb6834"}; LAB = {"raw_mean": "raw mean", "cpm_mean": "CP10K mean", "pseudobulk_cpm": "pooled CPM"}
c = pd.read_csv(RES / "d1_curves.csv"); panels = [("HCC", "marker_recovery"), ("COAD", "marker_recovery"), ("NSCLC", "marker_recovery"), ("PBMC", "rna_consistency"), ("brain", "rna_consistency"), ("bone_marrow", "rna_consistency")]
fig, ax = plt.subplots(2, 3, figsize=(12, 6.2), sharex=True)
for a, (ds, met) in zip(ax.ravel(), panels):
    for m, col in COL.items():
        q = c[(c.dataset == ds) & (c.metric == met) & (c.method == m)].groupby("frac").value.agg(["mean", "min", "max"]); a.fill_between(q.index, q["min"], q["max"], color=col, alpha=.18, lw=0); a.plot(q.index, q["mean"], "-o", color=col, lw=2, ms=4, label=LAB[m])
    a.set(title=f"{ds}: {'held-out markers' if met == 'marker_recovery' else 'RNA-consistent genes'}", ylim=(0, 1)); a.grid(axis="y", color="#e1e0d9", lw=.6)
for a in ax[1]: a.set_xlabel("fraction of cells per type (band: range of 5 seeds)")
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False); fig.tight_layout(rect=(0, .05, 1, 1)); fig.savefig(FIG / "fig1_learning_curves.png", dpi=150); plt.close(fig)
b = pd.read_csv(RES / "d2_by_type.csv"); b = b[b.method == "cpm_mean"]; names = ["HCC", "COAD", "NSCLC", "PBMC", "brain", "bone_marrow"]
fig, ax = plt.subplots(2, 3, figsize=(12, 6.2))
for a, ds in zip(ax.ravel(), names):
    q = b[b.dataset == ds]; a.scatter(q.mean_depth / 1e3, q.accuracy, s=20 + q.n_cells / q.n_cells.max() * 160, color="#2a78d6", alpha=.6, edgecolor="#fcfcfb"); a.set(title=ds, ylim=(-.05, 1.08), xlabel="mean depth of the type (thousands)"); a.xaxis.set_major_locator(plt.MaxNLocator(5)); a.set_xlim(left=0, right=q.mean_depth.max() / 1e3 * 1.25)
    if len(q) <= 8:
        for r in q.itertuples(): a.annotate(r.cell_type, (r.mean_depth / 1e3, r.accuracy), fontsize=6.5, color="#52514e", xytext=(3, 4), textcoords="offset points")
ax[0, 0].set_ylabel("accuracy of the type (CP10K mean)"); ax[1, 0].set_ylabel("accuracy of the type (CP10K mean)")
fig.suptitle("Accuracy by cell type and depth (point area: number of cells)", fontsize=9); fig.tight_layout(); fig.savefig(FIG / "fig2_depth_strata.png", dpi=150); plt.close(fig)
