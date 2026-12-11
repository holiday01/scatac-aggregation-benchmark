"""Decision table (frozen rule, PLAN.md) and figures. Reads results/*.csv only."""
from common import *

A = pd.read_csv(RES / "step1a_alpha_by_type.csv"); S1b = pd.read_csv(RES / "step1b_thinning.csv")
SIM = pd.read_csv(RES / "step2_simulation.csv"); C = pd.read_csv(RES / "step3_dev_compare.csv")
EL = A[A.eligible].copy()
EL["pass_a"] = (EL.alpha_global < 0.9) & (EL.alpha_hi < 1.0)

# (a) six groups: the two eligible types with the most cells per dataset
six = EL.sort_values("n_cells", ascending=False).groupby("cohort").head(2).sort_values(["cohort", "n_cells"], ascending=[True, False])
n_a = int(six.pass_a.sum()); a_ok = len(six) == 6 and n_a >= 4
ext = pd.concat([EL.loc[EL.groupby("cohort").median_depth.idxmin()], EL.loc[EL.groupby("cohort").median_depth.idxmax()]])
# (b)
b = SIM[SIM.alpha_sim < 1]
def errs(truth, m): return float(b[(b.truth == truth) & (b.method == m)].error.mean())
bt = {}
for truth in ("relative", "absolute"):
    e_c, e_p, e_k, e_r = (errs(truth, m) for m in ("cpm_mean", "pseudobulk_cpm", "calibrated", "raw_mean"))
    bt[truth] = dict(raw=e_r, cp10k=e_c, pooled=e_p, calibrated=e_k, rel_gain=(e_c - e_k) / e_c if e_c > 0 else float("nan"))
b_ok = bt["relative"]["cp10k"] > 0 and bt["relative"]["rel_gain"] >= 0.20
# (c)
dev = C[C.cohort.isin(COHORTS)]
r = dev.assign(absrho=dev.rho_mean_depth.abs(), absrho_med=dev.rho_median_depth.abs()).groupby("method").agg(
    absrho=("absrho", "mean"), absrho_med=("absrho_med", "mean"), markers=("markers_correct", "sum"), total=("markers_total", "sum"))
c1 = r.absrho["calibrated"] < r.absrho["cpm_mean"]; c2 = r.markers["calibrated"] >= 0.98 * r.markers["pseudobulk_cpm"]
c_ok = bool(c1 and c2)
verdict = "GO" if (a_ok and b_ok and c_ok) else "NO-GO"

lines = [f"VERDICT: {verdict}", "", f"(a) {n_a}/6 groups with alpha < 0.9 and upper CI < 1 (need >= 4): {'PASS' if a_ok else 'FAIL'}"]
lines.append(six[["cohort", "cell_type", "n_cells", "alpha_global", "alpha_lo", "alpha_hi", "pass_a"]].to_string(index=False))
lines += ["", f"    sensitivity, all {len(EL)} eligible types: {int(EL.pass_a.sum())} pass; lowest/highest-depth type per dataset: {int(ext.pass_a.sum())}/{len(ext)} pass",
          f"(b) simulation, relative truth, alpha_sim < 1: error CP10K {bt['relative']['cp10k']:.4f}, calibrated {bt['relative']['calibrated']:.4f}, "
          f"relative gain {bt['relative']['rel_gain']:+.1%} (need >= +20%): {'PASS' if b_ok else 'FAIL'}",
          f"    sensitivity, absolute truth: CP10K {bt['absolute']['cp10k']:.4f}, calibrated {bt['absolute']['calibrated']:.4f}, gain {bt['absolute']['rel_gain']:+.1%}",
          f"(c) dev data: mean |rho(mean depth, share)| calibrated {r.absrho['calibrated']:.3f} vs CP10K {r.absrho['cpm_mean']:.3f} ({'PASS' if c1 else 'FAIL'}); "
          f"markers calibrated {int(r.markers['calibrated'])}/{int(r.total['calibrated'])} vs pooled CPM {int(r.markers['pseudobulk_cpm'])} "
          f"(need >= {0.98 * r.markers['pseudobulk_cpm']:.1f}) ({'PASS' if c2 else 'FAIL'}): {'PASS' if c_ok else 'FAIL'}"]
(RES / "decision.txt").write_text("\n".join(lines) + "\n"); print("\n".join(lines))
json.dump(dict(verdict=verdict, a=dict(passed=a_ok, n=n_a), b=dict(passed=bool(b_ok), **bt), c=dict(passed=c_ok, **r.round(4).to_dict())),
          open(RES / "decision.json", "w"), indent=1, default=float)

# ── figures ──────────────────────────────────────────────────────────────────
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#c3c2b7", "axes.labelcolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e",
                     "axes.titlecolor": "#0b0b0b", "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
COL = {"HCC": "#2a78d6", "COAD": "#eb6834", "NSCLC": "#1baf7a"}; cv = pd.read_csv(RES / "step1a_curves.csv")
fig, ax = plt.subplots(1, 4, figsize=(14, 4), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.5]))
for i, c in enumerate(COL):
    for t, g in cv[cv.cohort == c].groupby("cell_type"):
        g = g.sort_values("mean_depth"); ax[i].plot(g.mean_depth / g.mean_depth.iloc[0], g.mean_rowsum / g.mean_rowsum.iloc[0], "-o", ms=3, lw=1.5, color=COL[c], alpha=.55)
    mx = (cv[cv.cohort == c].groupby("cell_type").mean_depth.max() / cv[cv.cohort == c].groupby("cell_type").mean_depth.min()).max()
    ax[i].plot([1, mx], [1, mx], color="#898781", lw=1, ls="--"); ax[i].set(xscale="log", yscale="log", title=f"{c} (one line per cell type)", xlabel="depth, relative to lowest bin")
ax[0].set_ylabel("gene-matrix row sum, relative\n(dashed: slope 1)")
o = EL.sort_values(["cohort", "alpha_global"]).reset_index(drop=True)
for y, q in o.iterrows():
    ax[3].plot([q.alpha_lo, q.alpha_hi], [y, y], color=COL[q.cohort], lw=2); ax[3].plot(q.alpha_global, y, "o", color=COL[q.cohort], ms=6, mec="#fcfcfb", mew=1)
ax[3].axvline(1, color="#898781", lw=1, ls="--"); ax[3].axvline(.9, color="#c3c2b7", lw=1, ls=":")
ax[3].set_yticks(range(len(o)), [f"{q.cohort} {q.cell_type}" for q in o.itertuples()], fontsize=7); ax[3].set(xlabel="global alpha (95% bootstrap CI)", title="alpha by type (dotted 0.9, dashed 1)")
fig.tight_layout(); fig.savefig(FIG / "fig1_depth_curves.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
MCOL = {"raw_mean": "#898781", "cpm_mean": "#2a78d6", "pseudobulk_cpm": "#eb6834", "calibrated": "#1baf7a"}
for j, truth in enumerate(("relative", "absolute")):
    for m, col in MCOL.items():
        q = SIM[(SIM.truth == truth) & (SIM.method == m)].groupby("alpha_sim").error.mean()
        ax[j].plot(q.index, q.values, "-o", color=col, ms=5, lw=2, label=m)
    ax[j].set(title=f"simulation, {truth} truth", xlabel="alpha_sim", xticks=[.6, .8, 1.0])
ax[0].set_ylabel("genes with wrong argmax type"); ax[1].legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout(); fig.savefig(FIG / "fig2_simulation.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for i, met in enumerate(["raw_mean", "capped_mean", "cpm_mean", "pseudobulk_cpm", "calibrated"]):
    q = dev[dev.method == met].set_index("cohort").reindex(list(COHORTS)); ax[0].bar(np.arange(3) + (i - 2) * .16, q.rho_mean_depth, .14, label=met,
             color=["#898781", "#c3c2b7", "#2a78d6", "#eb6834", "#1baf7a"][i])
    ax[1].bar(np.arange(3) + (i - 2) * .16, q.markers_correct / q.markers_total, .14, color=["#898781", "#c3c2b7", "#2a78d6", "#eb6834", "#1baf7a"][i])
ax[0].axhline(0, color="#898781", lw=1); ax[0].set(title="Spearman(type mean depth, share)", xticks=range(3), xticklabels=list(COHORTS)); ax[1].set(title="held-out markers in own lineage", xticks=range(3), xticklabels=list(COHORTS))
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=5, frameon=False); fig.tight_layout(rect=(0, .08, 1, 1)); fig.savefig(FIG / "fig3_dev_compare.png", dpi=150); plt.close(fig)
