"""Figures only (no decision): depth-signal curves with bootstrap CIs (Figure 1, replaces the one drawn by
04_decide.py) and the simulation panel with the legend outside the plot (Figure 2)."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c3c2b7",
                     "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e", "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
COL = {"HCC": "#2a78d6", "COAD": "#eb6834", "NSCLC": "#1baf7a"}
A = pd.read_csv(RES / "step1a_alpha_by_type.csv"); EL = A[A.eligible]
fig, ax = plt.subplots(1, 4, figsize=(15, 4.4), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.5]))
for i, name in enumerate(COHORTS):
    D = load_dev(name); rs = np.asarray(D["X"].sum(1)).ravel(); mx = 1
    for t in EL[EL.cohort == name].cell_type:
        m = np.where((D["lab"] == t) & np.isfinite(D["dep"]) & (D["dep"] > 0))[0]; d, r = D["dep"][m], rs[m]
        def curve(d, r):
            b = depth_bins(d); return np.array([d[b == k].mean() for k in range(NBINS)]), np.array([r[b == k].mean() for k in range(NBINS)])
        x, y = curve(d, r); boots = []
        for s in SEEDS:
            rng = np.random.default_rng(s)
            for _ in range(40):
                q = rng.integers(0, len(m), len(m)); xb, yb = curve(d[q], r[q]); boots.append(yb / yb[0])
        lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
        xs = x / x[0]; mx = max(mx, xs[-1]); ax[i].fill_between(xs, lo, hi, color=COL[name], alpha=.25, lw=0); ax[i].plot(xs, y / y[0], "-o", ms=3, lw=1.5, color=COL[name], alpha=.7)
    ax[i].plot([1, mx], [1, mx], color="#898781", lw=1, ls="--"); ax[i].set(xscale="log", yscale="log", title=f"{name}: one line per cell type", xlabel="depth, relative to lowest bin")
    del D
ax[0].set_ylabel("gene-matrix row sum, relative\n(dashed: slope 1; band: 95% CI)")
o = EL.sort_values(["cohort", "alpha_global"]).reset_index(drop=True)
for y, q in o.iterrows():
    ax[3].plot([q.alpha_lo, q.alpha_hi], [y, y], color=COL[q.cohort], lw=2); ax[3].plot(q.alpha_global, y, "o", color=COL[q.cohort], ms=6, mec="#fcfcfb", mew=1)
ax[3].axvline(1, color="#898781", lw=1, ls="--"); ax[3].axvline(.9, color="#898781", lw=1, ls=":")
ax[3].set_yticks(range(len(o)), [f"{q.cohort} {q.cell_type}" for q in o.itertuples()], fontsize=7); ax[3].set(xlabel="global alpha (95% bootstrap CI)", title="alpha by type (dotted: 0.9 threshold)")
fig.tight_layout(); fig.savefig(FIG / "fig1_depth_curves.png", dpi=150); plt.close(fig)
SIM = pd.read_csv(RES / "step2_simulation.csv"); MC = {"raw_mean": "#898781", "cpm_mean": "#2a78d6", "pseudobulk_cpm": "#eb6834", "calibrated": "#1baf7a"}
fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for j, tr in enumerate(("relative", "absolute")):
    for m, c in MC.items():
        q = SIM[(SIM.truth == tr) & (SIM.method == m)].groupby("alpha_sim").error.agg(["mean", "min", "max"])
        ax[j].plot(q.index, q["mean"], "-o", color=c, lw=2, ms=5, label=m)
    ax[j].set(title=f"simulation, {tr} truth", xlabel="alpha_sim", xticks=[.6, .8, 1.0])
ax[0].set_ylabel("genes with wrong argmax type")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False); fig.tight_layout(rect=(0, .07, 1, 1)); fig.savefig(FIG / "fig2_simulation.png", dpi=150); plt.close(fig)
