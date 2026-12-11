"""Decision (rule in PLAN.md). Reads results/*.csv only."""
from galib import *
S = pd.read_csv(RES / "scores.csv"); G = pd.read_csv(RES / "gains.csv"); H = pd.read_csv(RES / "g4.csv")
ME = "pseudobulk_cpm"; GAIN, SHARE = 0.03, 0.98
out = []
for k in ("G1", "G2", "G3"):
    g = G[(G.method == ME) & (G.definition == k)]; mm = g[g.dataset.isin(MULTI)]; dev = g[g.dataset == "dev markers"].iloc[0]
    wins = int(((mm.rna_gain >= GAIN) & (mm.lo > 0)).sum()); mk = dev.correct >= SHARE * dev.correct_g0
    out.append(dict(definition=k, sets_won=wins, gain_PBMC=float(mm[mm.dataset == "PBMC"].rna_gain.iloc[0]), gain_brain=float(mm[mm.dataset == "brain"].rna_gain.iloc[0]), gain_bone_marrow=float(mm[mm.dataset == "bone_marrow"].rna_gain.iloc[0]),
                    mean_gain=float(mm.rna_gain.mean()), dev_markers=int(dev.correct), dev_markers_g0=int(dev.correct_g0), marker_ok=bool(mk), BETTER=bool(wins >= 2 and mk)))
T = pd.DataFrame(out); T.to_csv(RES / "decision.csv", index=False)
better = T[T.BETTER]; pick = better.sort_values("mean_gain").definition.iloc[-1] if len(better) else None
h = H[(H.method == ME) & H.definition.str.startswith("G4_minus_best")]; n_head = int(((h.acc_mean >= GAIN) & (h.acc_min > 0)).sum())
lines = ["DEFINITION VERDICT: " + (f"{pick} is better than G0" if pick else "no definition is better than G0"), T.round(4).to_string(index=False),
         "", "HEADROOM (supervised peak links, held-out half; G4 minus best of G0-G3): " + ("a learned link has room" if n_head >= 2 else "no room by the rule") + f" ({n_head}/3 sets)", h.round(4).to_string(index=False),
         "", "scores (pooled CPM):", S[S.method == ME].pivot_table(index="definition", columns="dataset", values=["rna_consistency", "markers_correct"], aggfunc="first").round(3).to_string()]
(RES / "decision.txt").write_text("\n".join(lines) + "\n"); print("\n".join(lines))
