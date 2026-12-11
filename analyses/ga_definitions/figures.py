"""Figure from results/*.csv (no decisions). Left: RNA-consistency by definition on all cells; right: held-out halves with the supervised links."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from galib import *
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": "#52514e",
                     "xtick.color": "#52514e", "ytick.color": "#52514e", "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
C = {"G0": "#2a78d6", "G1": "#eb6834", "G2": "#1baf7a", "G3": "#898781", "G4": "#eda100"}; L = {"G0": "G0 body + 2 kb", "G1": "G1 distance-weighted", "G2": "G2 promoter only", "G3": "G3 body only", "G4": "G4 learned links"}
S = pd.read_csv(RES / "scores.csv"); H = pd.read_csv(RES / "g4.csv"); M = "pseudobulk_cpm"; sets = ["PBMC", "brain", "bone_marrow"]
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2), sharey=True)
for i, k in enumerate(("G0", "G1", "G2", "G3")):
    q = S[(S.method == M) & (S.definition == k)].set_index("dataset").rna_consistency.reindex(sets); ax[0].bar(np.arange(3) + (i - 1.5) * .2, q, .18, color=C[k], label=L[k])
for i, k in enumerate(("G0", "G1", "G2", "G3", "G4")):
    q = H[(H.method == M) & (H.definition == k)].set_index("dataset").reindex(sets); x = np.arange(3) + (i - 2) * .16; ax[1].bar(x, q.acc_mean, .14, color=C[k], label=L[k]); ax[1].errorbar(x, q.acc_mean, yerr=[q.acc_mean - q.acc_min, q.acc_max - q.acc_mean], fmt="none", ecolor="#52514e", lw=1)
ax[0].set(title="all cells", xticks=range(3), xticklabels=sets, ylabel="RNA-consistent informative genes (pooled CPM)", ylim=(0, .85)); ax[1].set(title="held-out half (range of 5 splits)", xticks=range(3), xticklabels=sets)
for a in ax: a.grid(axis="y", color="#e1e0d9", lw=.6); a.set_axisbelow(True)
h, l = ax[1].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=5, frameon=False, fontsize=8); fig.tight_layout(rect=(0, .08, 1, 1)); fig.savefig(FIG / "fig1_definitions.png", dpi=150); plt.close(fig)
