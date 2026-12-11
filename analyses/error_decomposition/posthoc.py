"""POST HOC (written after the verdict; not part of the rules). CP10K mean only.
 A. accuracy vs number of cells per type (is the error in rare types rather than low-depth types?)
 B. leave-one-type-out: same-marker accuracy when a type is dropped (COAD, NSCLC)
 C. thresholds at which each rule would fire"""
from decompose import *
bt = pd.read_csv(RES / "d2_by_type.csv"); bt = bt[bt.method == "cpm_mean"]; rows = []
for ds, g in bt.groupby("dataset"):
    if len(g) < 3: continue
    rows.append(dict(dataset=ds, n_types=len(g), rho_ncells_accuracy=float(spearmanr(g.n_cells, g.accuracy)[0]), rho_depth_accuracy=float(spearmanr(g.mean_depth, g.accuracy)[0]),
                     rho_ncells_depth=float(spearmanr(g.n_cells, g.mean_depth)[0])))
pd.DataFrame(rows).to_csv(RES / "posthoc_cells_vs_accuracy.csv", index=False)
out = []
for name in ("COAD", "NSCLC"):
    d = load_dev(name); P0, _ = d.profiles(np.arange(len(d.lab))); k0, i0 = marker_acc(d, P0["cpm_mean"], d.types); d0 = dict(zip(k0, i0))
    for t in d.types:
        use = [x for x in d.types if x != t]; P1, _ = d.profiles(np.where(d.lab != t)[0]); k1, i1 = marker_acc(d, P1["cpm_mean"], use); same = [g for g in k1]
        out.append(dict(dataset=name, dropped_type=t, n_cells=int((d.lab == t).sum()), markers_kept=len(same), same_marker_before=float(np.mean([d0[g] for g in same])), same_marker_after=float(i1.mean())))
pd.DataFrame(out).to_csv(RES / "posthoc_leave_one_type.csv", index=False)
A = pd.read_csv(RES / "assignment.csv"); rows = []
for r in A.itertuples():
    rows.append(dict(dataset=r.dataset, d1_gain=r.gain, d1_ci_lo=r.gain_lo, d2_low_types_worst=r.low_types_worst, d3_explained=r.d3_explained, label_gain=r.label_gain, label_control_max=r.label_control_max))
pd.DataFrame(rows).to_csv(RES / "posthoc_thresholds.csv", index=False)
print(pd.read_csv(RES / "posthoc_cells_vs_accuracy.csv").round(2).to_string()); print(pd.DataFrame(out).round(3).to_string())
