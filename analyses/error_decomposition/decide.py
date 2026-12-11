"""Assignment table (rules in PLAN.md). Reads results/*.csv only."""
from edlib import *
X_, Y_, Z_ = 0.01, 0.10, 0.05
METHOD = "cpm_mean"
G = pd.read_csv(RES / "d1_gain.csv"); S = pd.read_csv(RES / "d2_summary.csv"); D3 = pd.read_csv(RES / "d3_summary.csv"); D4 = pd.read_csv(RES / "d4_labels.csv")
PRIMARY = {"HCC": "marker_recovery", "COAD": "marker_recovery", "NSCLC": "marker_recovery", "PBMC": "rna_consistency", "brain": "rna_consistency", "bone_marrow": "rna_consistency"}


def assign(method):
    out = []
    for ds, metric in PRIMARY.items():
        g = G[(G.dataset == ds) & (G.metric == metric) & (G.method == method)].iloc[0]; s = S[(S.dataset == ds) & (S.method == method)].iloc[0]
        var_gain = g.gain_last_doubling > X_ and g.lo > 0; low_worst = s.high_minus_low_half >= 0.05 and s.lo > 0
        variance = bool(var_gain and low_worst); plateau = bool(g.gain_last_doubling <= X_)
        up = lab = None; up_r = lab_r = np.nan; fired = {}
        if variance: fired["VARIANCE"] = g.gain_last_doubling / X_
        d3 = D3[D3.dataset == ds]; d4 = D4[(D4.dataset == ds) & (D4.method == method)]
        if len(d3):
            q = d3.iloc[0]; up = bool(plateau and q.mcfadden_cv > Y_ and q.lo > 0); up_r = q.mcfadden_cv
            if up: fired["UPSTREAM"] = q.mcfadden_cv / Y_
        if len(d4):
            q = d4.iloc[0]; lab = bool(q.gain > Z_ and q.lo > 0 and q.gain > q.control_gain_max); lab_r = q.gain
            if lab: fired["LABEL"] = q.gain / Z_
        dom = max(fired, key=fired.get) if fired else "none (unresolved)"
        out.append(dict(dataset=ds, method=method, metric=metric, acc_100=g.acc_100, gain=g.gain_last_doubling, gain_lo=g.lo, gain_hi=g.hi, plateau=plateau,
                        depth_half_diff=s.high_minus_low_half, depth_lo=s.lo, depth_hi=s.hi, low_types_worst=bool(low_worst),
                        d3_explained=up_r if len(d3) else np.nan, d3_lo=float(d3.iloc[0].lo) if len(d3) else np.nan, d3_hi=float(d3.iloc[0].hi) if len(d3) else np.nan,
                        label_gain=lab_r if len(d4) else np.nan, label_lo=float(d4.iloc[0].lo) if len(d4) else np.nan, label_hi=float(d4.iloc[0].hi) if len(d4) else np.nan,
                        label_control_max=float(d4.iloc[0].control_gain_max) if len(d4) else np.nan,
                        VARIANCE=variance, UPSTREAM=("n/t" if up is None else up), LABEL=("n/t" if lab is None else lab), dominant=dom))
    return pd.DataFrame(out)


A = assign(METHOD); A.to_csv(RES / "assignment.csv", index=False); sens = pd.concat([assign(m) for m in METHODS]); sens.to_csv(RES / "assignment_all_methods.csv", index=False)
fired = A[A.dominant != "none (unresolved)"]; n = len(A)
if len(fired) * 2 < n: rec = "fewer than half of the datasets have a fired rule: no new algorithm recommended"
else: rec = "dominant source: " + fired.dominant.value_counts().idxmax()
txt = A.to_string(index=False) + "\n\nfired rules: " + str(len(fired)) + f"/{n}; " + rec + "\nsensitivity (dominant by method):\n" + sens.pivot(index="dataset", columns="method", values="dominant").to_string() + "\n"
(RES / "decision.txt").write_text(txt); print(txt)
