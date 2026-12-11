"""Figures of the pre-specified outcomes (no new analysis)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gwlib as L

FIG = L.HERE / "figures"; FIG.mkdir(exist_ok=True)
NAMES = {"raw_mean": "raw mean", "cpm_mean": "CP10K mean", "pseudobulk_cpm": "pooled CPM",
         "lognorm_mean": "log-normalized mean", "coverage_matched": "coverage-matched"}
COL = {"raw_mean": "#c0504d", "cpm_mean": "#4f81bd", "pseudobulk_cpm": "#1f497d",
       "lognorm_mean": "#9bbb59", "coverage_matched": "#7f7f7f"}
GNAME = {"E": "erythroid", "P": "platelet", "M": "monocyte", "L": "lymphocyte", "G": "granulocyte"}


def main():
    full = pd.read_csv(L.RES / "full.csv"); lodo = pd.read_csv(L.RES / "lodo.csv")
    f = full[full.set == "primary"]; G = list(L.GROUPS)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    for ax, an, lab in [(axes[0], "a1", "A1 margin (-log10 p, expected minus best other)"),
                        (axes[1], "a2", "A2 margin (mean z, expected minus best other)")]:
        w = 0.16
        for i, s in enumerate(L.STRATS):
            x = np.arange(len(G)) + (i - 2) * w
            y = [f[(f.strategy == s) & (f.group == g)][f"{an}_margin"].iloc[0] for g in G]
            ax.bar(x, y, w, color=COL[s], label=NAMES[s])
            for j, g in enumerate(G):
                v = lodo[(lodo.strategy == s) & (lodo.group == g)][f"{an}_margin"].values
                ax.scatter(np.full(len(v), x[j]), v, s=4, color="k", zorder=3)
        ax.axhline(0, color="k", lw=0.6); ax.set_xticks(np.arange(len(G)))
        ax.set_xticklabels([GNAME[g] for g in G]); ax.set_ylabel(lab, fontsize=8)
    axes[0].legend(fontsize=7, frameon=False)
    fig.suptitle("Blood-trait GWAS genes vs bone-marrow types: >0 means an expected type ranks first "
                 "(bars: all cells; dots: leave one donor out)", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "fig1_margins.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
