"""Apply the decision rule of PLAN.md to results/full.csv and results/lodo.csv."""
import json
import pandas as pd
import gwlib as L


def verdict(full, lodo, analysis, base, norms, groups):
    f = full[(full.set == "primary") & full.group.isin(groups)]
    cc = {s: int(f[f.strategy == s][f"{analysis}_correct"].sum()) for s in [base] + norms}
    m = lodo[lodo.group.isin(groups)].groupby(["left_out", "strategy"])[f"{analysis}_margin"].mean().unstack()
    wins = {s: int((m[s] > m[base]).sum()) for s in norms}
    if all(cc[s] >= cc[base] + 1 for s in norms) and all(wins[s] >= 8 for s in norms):
        v = "SUPPORTED"
    elif all(cc[base] >= cc[s] for s in norms):
        v = "NOT SUPPORTED"
    else:
        v = "INCONCLUSIVE"
    return dict(analysis=analysis, base=base, norms=norms, groups=groups, correct=cc, lodo_wins_of_10=wins,
                lodo_replicates=int(len(m)), verdict=v)


def main():
    full = pd.read_csv(L.RES / "full.csv"); lodo = pd.read_csv(L.RES / "lodo.csv")
    G5 = list(L.GROUPS); G4 = [g for g in G5 if g != "E"]
    out = {
        "H-A_A1_primary": verdict(full, lodo, "a1", "raw_mean", ["cpm_mean", "pseudobulk_cpm"], G5),
        "H-A_A2_secondary": verdict(full, lodo, "a2", "raw_mean", ["cpm_mean", "pseudobulk_cpm"], G5),
        "H-B_A1_secondary": verdict(full, lodo, "a1", "lognorm_mean", ["cpm_mean"], G5),
        "sensitivity_H-A_A1_without_E": verdict(full, lodo, "a1", "raw_mean", ["cpm_mean", "pseudobulk_cpm"], G4),
    }
    json.dump(out, open(L.RES / "decision.json", "w"), indent=1)
    with open(L.RES / "decision.txt", "w") as fh:
        for k, v in out.items():
            line = f"{k}: {v['verdict']}  correct={v['correct']}  LODO wins={v['lodo_wins_of_10']}"
            print(line); fh.write(line + "\n")


if __name__ == "__main__":
    main()
