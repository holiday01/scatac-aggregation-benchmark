"""Full data, leave-one-donor-out and negative controls (PLAN.md). Decision in decide.py."""
import json
import numpy as np, pandas as pd
import gwlib as L

TSV = L.HERE / "gwas" / "associations.tsv"


def evaluate(Pfull, types, ucols, sets, tag):
    rows = []
    for s, P in Pfull.items():
        PU = P[:, ucols]; M = L.top_sets(PU); Z = L.zrows(PU)
        for g, gm in sets.items():
            exp = L.GROUPS[g][1] if g in L.GROUPS else set()
            r = L.eval_group(PU, M, Z, types, gm, exp); r.update(strategy=s, group=g, set=tag); rows.append(r)
    return rows


def main():
    X, genes, lab, donor, det = L.load_bm()
    ucols = np.where(det >= 0.01)[0]; U = genes[ucols]; L.log(f"universe {len(U)} genes")
    types = sorted(set(lab)); assert len(types) == 22
    sets, height, raw = L.group_sets(TSV, U, "drop")
    shared, _, _ = L.group_sets(TSV, U, "keep")
    pos = {g: i for i, g in enumerate(U)}
    mask = lambda s: np.isin(np.arange(len(U)), [pos[x] for x in s])  # noqa: E731
    json.dump({"primary": {g: sorted(s) for g, s in sets.items()}, "shared": {g: sorted(s) for g, s in shared.items()},
               "height": sorted(height)}, open(L.RES / "genesets.json", "w"), indent=0)
    L.log("sizes primary " + str({g: len(s) for g, s in sets.items()}) + " shared " +
          str({g: len(s) for g, s in shared.items()}) + f" height {len(height)}")

    # full data
    P = L.profiles(X, lab, types)
    prim = {g: mask(s) for g, s in sets.items()}
    rows = evaluate(P, types, ucols, prim, "primary")
    rows += evaluate(P, types, ucols, {g: mask(s) for g, s in shared.items()}, "shared")
    rows += evaluate(P, types, ucols, {"HEIGHT": mask(height)}, "negative_control")
    pd.DataFrame(rows).to_csv(L.RES / "full.csv", index=False); L.log("full done")

    # leave one donor out
    lrows = []
    for d in sorted(set(donor)):
        k = donor != d; vc = pd.Series(lab[k]).value_counts(); ty = sorted(vc.index[vc >= L.MIN_CELLS])
        kk = k & np.isin(lab, ty)
        Pd = L.profiles(X[kk], lab[kk], ty)
        for r in evaluate(Pd, ty, ucols, prim, "primary"):
            r.update(left_out=d, n_types=len(ty)); lrows.append(r)
        L.log(f"LODO {d} types {len(ty)}")
    pd.DataFrame(lrows).to_csv(L.RES / "lodo.csv", index=False)

    # N2 random sets matched on detection-rate deciles
    rng = np.random.default_rng(0); dU = det[ucols]
    edges = np.quantile(dU, np.linspace(0, 1, 11)); dec = np.clip(np.searchsorted(edges, dU, side="right") - 1, 0, 9)
    byd = [np.where(dec == i)[0] for i in range(10)]
    hi = [types.index(t) for t in L.HIGH3]; nrows = []
    for g, gm in prim.items():
        need = np.bincount(dec[gm], minlength=10); R = np.zeros((len(U), 1000), dtype=np.float32)
        for j in range(1000):
            idx = np.concatenate([rng.choice(byd[i], need[i], replace=False) for i in range(10) if need[i]])
            R[idx, j] = 1.0
        n_set = int(gm.sum())
        for s, Pm in P.items():
            PU = Pm[:, ucols]; M = L.top_sets(PU).astype(np.float32); Z = L.zrows(PU)
            a = M @ R; p = L.fisher_greater(a, n_set, M.sum(1)[:, None], len(U))
            anysig = np.array([(L.bh(p[:, j]) < L.FDR).any() for j in range(1000)])
            top2 = np.argmax(Z.astype(np.float32) @ R / n_set, 0)
            nrows.append(dict(strategy=s, group=g, n_genes=n_set, a1_any_sig=float(anysig.mean()),
                              a2_top_high3=float(np.isin(top2, hi).mean()),
                              a2_top_mode=types[int(np.bincount(top2, minlength=len(types)).argmax())]))
        L.log(f"N2 {g}")
    pd.DataFrame(nrows).to_csv(L.RES / "negctrl_random.csv", index=False)


if __name__ == "__main__":
    main()
