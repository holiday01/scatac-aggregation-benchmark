"""Error decomposition D1-D5 (PLAN.md). One command: bash run_all.sh"""
import argparse
from edlib import *


# ── D1 ───────────────────────────────────────────────────────────────────────
def strat_idx(d, frac, rng):
    out = []
    for t in range(len(d.types)):
        m = np.where(d.li == t)[0]; k = len(m) if frac >= 1 else max(min(10, len(m)), int(round(frac * len(m))))
        out.append(np.sort(rng.choice(m, k, replace=False)) if k < len(m) else m)
    return np.concatenate(out)


def run_d1(d, rows, gains):
    multi = hasattr(d, "n_shared"); has_panel = bool(d.panel); store = {}
    for f in FRACS:
        for s in (SEEDS if f < 1 else [0]):
            P, n = d.profiles(strat_idx(d, f, np.random.default_rng([s, int(f * 1000)])))
            for m in METHODS:
                q = {}
                if multi:
                    it = rna_items(P[m], d); q["rna_consistency"] = it; store.setdefault((m, "rna", f), []).append(it)
                    rows.append(dict(dataset=d.name, metric="spearman_vs_rna", method=m, frac=f, seed=s, value=type_spearman(P[m], d)))
                if has_panel:
                    it = marker_items(P[m], d)[1]; store.setdefault((m, "marker", f), []).append(it); q["marker_recovery"] = it
                for k, v in q.items(): rows.append(dict(dataset=d.name, metric=k, method=m, frac=f, seed=s, value=float(v.mean()), n_items=len(v)))
    for m in METHODS:
        for tag, metric in (("rna", "rna_consistency"), ("marker", "marker_recovery")):
            if (m, tag, 1.0) not in store: continue
            c100, c50 = store[(m, tag, 1.0)][0], np.mean(store[(m, tag, 0.5)], 0)
            g, lo, hi = boot_mean_diff(c100, c50, np.random.default_rng(0))
            seeds50 = [x.mean() for x in store[(m, tag, 0.5)]]
            gains.append(dict(dataset=d.name, metric=metric, method=m, acc_100=float(c100.mean()), acc_50_mean=float(np.mean(seeds50)),
                              acc_50_min=float(np.min(seeds50)), acc_50_max=float(np.max(seeds50)), gain_last_doubling=g, lo=lo, hi=hi, n_items=len(c100)))


def rna_ceiling(d):
    """agreement of two random half-split RNA references on the informative genes"""
    out = []
    for s in SEEDS:
        rng = np.random.default_rng(s); A = np.zeros(len(d.lab), bool)
        for t in range(len(d.types)):
            m = np.where(d.li == t)[0]; rng.shuffle(m); A[m[: len(m) // 2]] = True
        R1, R2 = B.m_cpm(d.RX[A], d.lab[A], d.types), B.m_cpm(d.RX[~A], d.lab[~A], d.types)
        a1, a2 = R1[:, d.rg_idx].argmax(0), R2[:, d.rg_idx].argmax(0)
        out.append(float((a1[d.inf] == a2[d.inf]).mean()))
    return out


# ── D2 ───────────────────────────────────────────────────────────────────────
def run_d2(d, bytype, summ, terc):
    P, n = d.profiles(np.arange(len(d.lab))); md = np.array([d.dep[d.li == t].mean() for t in range(len(d.types))]); multi = hasattr(d, "n_shared")
    genes_mean = np.asarray(d.Xn.mean(0)).ravel()
    for m in METHODS:
        if multi:
            it = rna_items(P[m], d); tgt = d.rna_arg[d.inf]; gmean = genes_mean[: d.n_shared][d.inf]
        else:
            keep, it = marker_items(P[m], d); tgt = np.array([d.types.index(next(iter(d.panel[g]))) for g in keep]); gi = {g: i for i, g in enumerate(d.genes)}
            gmean = np.array([genes_mean[gi[g]] for g in keep])
        by = {t: it[tgt == t] for t in range(len(d.types)) if (tgt == t).any()}
        ts = sorted(by); acc = np.array([by[t].mean() for t in ts])
        for t in ts: bytype.append(dict(dataset=d.name, method=m, cell_type=d.types[t], n_cells=int(n[t]), mean_depth=float(md[t]), n_items=len(by[t]), accuracy=float(by[t].mean())))
        rho = float(spearmanr(md[ts], acc)[0]) if len(ts) > 2 else np.nan
        # by-type depth order restricted to types that carry items
        order = [t for t in np.argsort(md) if t in by]; k = len(order) // 2; by2 = {i: by[t] for i, t in enumerate(order)}
        diff, lo, hi, l, h = half_diff(by2, np.array([md[t] for t in order]), np.random.default_rng(0))
        summ.append(dict(dataset=d.name, method=m, n_types=len(ts), rho_depth_accuracy=rho, high_minus_low_half=diff, lo=lo, hi=hi))
        q = np.digitize(gmean, np.quantile(gmean, [1 / 3, 2 / 3]))
        for tl in range(3):
            v = it[q == tl]; b = [v[np.random.default_rng(i).integers(0, len(v), len(v))].mean() for i in range(500)]
            terc.append(dict(dataset=d.name, method=m, tercile=["low", "mid", "high"][tl], n=len(v), accuracy=float(v.mean()), lo=float(np.percentile(b, 2.5)), hi=float(np.percentile(b, 97.5))))


# ── D3 ───────────────────────────────────────────────────────────────────────
def gene_table():
    rows = {}
    with open(GTF) as f:
        for line in f:
            if line[0] == "#": continue
            p = line.split("\t")
            if p[2] != "gene": continue
            g = p[8].split('gene_name "')[1].split('"')[0]
            if g in rows: continue
            s, e, st = int(p[3]), int(p[4]), p[6]; rows[g] = (p[0], s, e, st)
    return rows


def peak_positions(name):
    if name == "bone_marrow":
        a = ad.read_h5ad(BASE / "data/raw/multiome_bmmc_neurips/bmmc_multiome.h5ad", backed="r")
        n = np.array(a.var_names[(a.var.feature_types == "ATAC").values]); parts = [x.rsplit("-", 2) for x in n]
        return pd.DataFrame(dict(chrom=[p[0] for p in parts], start=[int(p[1]) for p in parts], end=[int(p[2]) for p in parts]))
    import h5py
    h = {"PBMC": "data/raw/multiome_pbmc10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5", "brain": "data/raw/multiome_brain3k/human_brain_3k_filtered_feature_bc_matrix.h5"}[name]
    f = h5py.File(BASE / h); ft = np.array([x.decode() for x in f["matrix/features/feature_type"][:]]); iv = np.array([x.decode() for x in f["matrix/features/interval"][:]])
    iv = iv[ft == "Peaks"]; ch = [x.split(":")[0] for x in iv]; se = [x.split(":")[1].split("-") for x in iv]
    return pd.DataFrame(dict(chrom=ch, start=[int(x[0]) for x in se], end=[int(x[1]) for x in se]))


def gene_features(genes, name):
    G, pk = gene_table(), peak_positions(name); by = {c: q for c, q in pk.groupby("chrom")}; rows = []
    for g in genes:
        if g not in G: rows.append((g, np.nan, np.nan, np.nan)); continue
        c, s, e, st = G[g]; ps, pe = (s - 2000, e) if st == "+" else (s, e + 2000); tss = s if st == "+" else e; q = by.get(c)
        if q is None: rows.append((g, np.log10(e - s + 1), 0, 6.0)); continue
        ov = int(((q.end.values >= ps) & (q.start.values <= pe)).sum()); dist = np.maximum(0, np.maximum(q.start.values - tss, tss - q.end.values)).min()
        rows.append((g, np.log10(e - s + 1), ov, np.log10(1 + dist)))
    return pd.DataFrame(rows, columns=["gene", "log10_length", "n_peaks", "log10_tss_dist"])


def run_d3(d, out):
    P, _ = d.profiles(np.arange(len(d.lab))); A = P["cpm_mean"][:, : d.n_shared]; R = d.R; genes = d.genes[: d.n_shared]
    LA, LR = np.log2(A + 0.01), np.log2(R + 0.1); x, y = LA.ravel(), LR.ravel(); b, a = np.polyfit(x, y, 1); E = LR - (a + b * LA)   # types x genes
    me = E.mean(0); same = np.maximum((E > 0).mean(0), (E < 0).mean(0)); F = gene_features(genes, d.name)
    T = pd.DataFrame(dict(gene=genes, mean_resid=me, sign_consistency=same, atac_mean=A.mean(0), rna_mean=R.mean(0), informative=d.inf))
    T = T.merge(F, on="gene", how="left"); sysm = T[(T.sign_consistency >= .8) & (T.mean_resid.abs() > 1)].sort_values("mean_resid")
    sysm.to_csv(RES / f"d3_systematic_{d.name}.csv", index=False)
    inf = d.inf; arg = A.argmax(0)[inf]; D = (arg != d.rna_arg[inf]).astype(int)                                                           # pattern disagreement
    feats = ["log10_length", "n_peaks", "log10_tss_dist"]; FI = T.loc[inf, feats + ["atac_mean", "rna_mean"]].copy(); ok = FI[feats].notna().all(1).values
    Xf = FI.loc[ok, feats].values; y_d = D[ok]; m, n = mcfadden_cv(Xf, y_d); r2 = mcfadden_r2(m, n, np.random.default_rng(0))
    ext = FI.loc[ok, feats].assign(a=np.log10(FI.atac_mean[ok] + 1e-3), r=np.log10(FI.rna_mean[ok] + 1e-3)).values; m2, n2 = mcfadden_cv(ext, y_d); r2e = mcfadden_r2(m2, n2, np.random.default_rng(0))
    # pattern Spearman per gene vs features
    rk = lambda M: np.apply_along_axis(rankdata, 0, M); Ra, Rb = rk(A[:, inf]), rk(R[:, inf]); Ra = Ra - Ra.mean(0); Rb = Rb - Rb.mean(0); sg = (Ra * Rb).sum(0) / (np.sqrt((Ra ** 2).sum(0) * (Rb ** 2).sum(0)) + 1e-12)
    from sklearn.linear_model import LinearRegression; from sklearn.model_selection import KFold
    pr = np.zeros(ok.sum()); 
    for tr, te in KFold(5, shuffle=True, random_state=0).split(Xf): pr[te] = LinearRegression().fit(Xf[tr], sg[ok][tr]).predict(Xf[te])
    r2s = 1 - ((sg[ok] - pr) ** 2).sum() / ((sg[ok] - sg[ok].mean()) ** 2).sum()
    cors = {}
    for f in feats: cors[f"rho_resid_{f}"] = float(spearmanr(T[f], T.mean_resid, nan_policy="omit")[0]); cors[f"rho_disagree_{f}"] = float(spearmanr(FI.loc[ok, f], y_d)[0])
    out.append(dict(dataset=d.name, n_informative=int(inf.sum()), disagree_rate=float(D.mean()), mcfadden_cv=r2[0], lo=r2[1], hi=r2[2],
                    mcfadden_extended=r2e[0], lo_ext=r2e[1], hi_ext=r2e[2], r2_pattern_spearman=float(r2s), n_systematic=len(sysm), n_shared=len(T), n_over=int((sysm.mean_resid < 0).sum()), n_under=int((sysm.mean_resid > 0).sum()), **cors))


# ── D4 ───────────────────────────────────────────────────────────────────────
COAD_PANEL = {'Macrophage': ['CD68', 'MRC1', 'CSF1R', 'CD163', 'MARCO', 'C1QA', 'C1QB', 'C1QC', 'APOE', 'TREM2', 'VSIG4', 'STAB1', 'MSR1', 'CD14', 'FCGR3A'],
              'Monocyte': ['FCN1', 'S100A8', 'S100A9', 'VCAN', 'LYZ', 'CSTA', 'IL1B', 'EREG'], 'Neutrophil': ['CXCR2', 'CXCR1', 'FPR1', 'FPR2', 'CSF3R', 'ELANE', 'MPO'],
              'T_NK': ['CD3D', 'CD3E', 'CD3G', 'CD8A', 'CD8B', 'CD4', 'NKG7', 'KLRB1', 'GZMA', 'GZMB', 'PRF1', 'GNLY', 'IL7R'],
              'B_cell': ['CD19', 'MS4A1', 'CD79A', 'CD79B', 'PAX5', 'JCHAIN', 'IGHA1', 'IGHG1'], 'Mast': ['TPSAB1', 'TPSB2', 'KIT', 'CPA3'],
              'Epithelial': ['EPCAM', 'KRT8', 'KRT18', 'KRT19', 'KRT20', 'CDX2'], 'Fibroblast': ['COL1A1', 'COL1A2', 'COL3A1', 'DCN', 'LUM', 'PDGFRA', 'FAP'],
              'Endothelial': ['PECAM1', 'VWF', 'CDH5', 'KDR']}


def flag_coad():
    """clusters renamed by per-cell CP10K scoring of the same panel (broad names); True = flagged cell"""
    cohort, rel = DEV["COAD"]; a = ad.read_h5ad(BASE / rel); X = a.X.tocsr().astype(np.float32); tot = np.asarray(X.sum(1)).ravel()
    Xn = sp.diags((1e4 / np.maximum(tot, 1)).astype(np.float32)) @ X; gi = {g: i for i, g in enumerate(a.var_names.astype(str))}
    full = ad.read_h5ad(BASE / "data/processed/COAD/coad_atac_geneactivity_full.h5ad", backed="r").obs.loc[a.obs_names]; cl = full.leiden.astype(str).values
    S = {}
    for ct, gs in COAD_PANEL.items():
        c = [gi[g] for g in gs if g in gi]; S[ct] = pd.Series(np.asarray(Xn[:, c].mean(1)).ravel()).groupby(cl).mean()
    Z = pd.DataFrame(S); Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-9); new = Z.idxmax(1).replace({"Monocyte": "Other_Myeloid", "Neutrophil": "Other_Myeloid"})
    old = pd.Series(full.cell_type_broad.astype(str).values).groupby(cl).first(); fl = {c: new[c] != old[c] for c in new.index}
    tab = pd.DataFrame(dict(cluster=new.index, n=pd.Series(cl).value_counts()[new.index].values, assigned=old[new.index].values, cp10k_name=new.values)); tab["flagged"] = [fl[c] for c in tab.cluster]
    return dict(zip(a.obs_names.astype(str), [fl[c] for c in cl])), tab


def marker_acc(d, P, use_types):
    """accuracy of panel genes whose accepted types intersect use_types (profiles restricted to these types)."""
    gi = {g: i for i, g in enumerate(d.genes)}; ti = [d.types.index(t) for t in use_types]
    keep = [g for g in d.panel if g in gi and d.panel[g] & set(use_types)]
    return keep, np.array([use_types[int(P[ti, gi[g]].argmax())] in d.panel[g] for g in keep], float)


def run_d4(d, out):
    rng = np.random.default_rng(0); all_types = d.types
    if d.name == "NSCLC": flagged_types = [t for t in ("Epithelial", "Endothelial", "Fibroblast") if t in d.types]; keep_cells = ~np.isin(d.lab, flagged_types)
    else:
        fl, tab = flag_coad(); tab.to_csv(RES / "d4_coad_clusters.csv", index=False)
        keep_cells = np.array([not fl.get(n, False) for n in d.names]); flagged_types = []
    P0, _ = d.profiles(np.arange(len(d.lab)))
    for m in METHODS:
        idx0 = list(range(len(all_types)))
        k0, i0 = marker_acc(d, P0[m], all_types)
        use = [t for t in all_types if (d.lab[keep_cells] == t).sum() >= 20]
        P1, _ = d.profiles(np.where(keep_cells)[0]); k1, i1 = marker_acc(d, P1[m], use)
        same = [g for g in k1]; d0 = dict(zip(k0, i0)); same0 = np.array([d0[g] for g in same])
        b = [(i1[q].mean() - i0[rng.integers(0, len(i0), len(i0))].mean()) for q in [rng.integers(0, len(i1), len(i1)) for _ in range(2000)]]
        wrong_total = int((i0 == 0).sum()); wrong_flag = int(sum(1 for g, v in zip(k0, i0) if v == 0 and not (d.panel[g] & set(use))))
        # size-matched random removals
        ctrl = []
        for s in SEEDS:
            r = np.random.default_rng([s, 7])
            if d.name == "NSCLC":
                combos = [c for c in __import__("itertools").combinations(all_types, len(flagged_types)) if set(c) != set(flagged_types)]
                c = set(combos[r.integers(len(combos))]); kc = ~np.isin(d.lab, list(c)); uu = [t for t in all_types if t not in c]
            else:
                kc = np.ones(len(d.lab), bool)
                for t in all_types:
                    ni = int((~keep_cells & (d.lab == t)).sum()); mm = np.where(d.lab == t)[0]; kc[r.choice(mm, min(ni, len(mm)), replace=False)] = False
                uu = [t for t in all_types if (d.lab[kc] == t).sum() >= 20]
            Pc, _ = d.profiles(np.where(kc)[0]); kk, ii = marker_acc(d, Pc[m], uu); ctrl.append(float(ii.mean() - i0.mean()))
        out.append(dict(dataset=d.name, method=m, n_flagged_cells=int((~keep_cells).sum()), acc_before=float(i0.mean()), n_before=len(i0), acc_after=float(i1.mean()), n_after=len(i1),
                        gain=float(i1.mean() - i0.mean()), lo=float(np.percentile(b, 2.5)), hi=float(np.percentile(b, 97.5)), same_marker_before=float(same0.mean()), same_marker_after=float(i1.mean()),
                        wrong_markers=wrong_total, wrong_targeting_flagged=wrong_flag, control_gain_mean=float(np.mean(ctrl)), control_gain_max=float(np.max(ctrl))))


# ── D5 ───────────────────────────────────────────────────────────────────────
def run_d5(d, out, acc):
    combos = [(dn, t) for dn in sorted(set(d.donor)) for t in range(len(d.types)) if ((d.donor == dn) & (d.li == t)).sum() >= 20]
    Y, P_by = [], {}
    for dn, t in combos:
        idx = np.where((d.donor == dn) & (d.li == t))[0]; v = np.asarray(d.Xn[idx].mean(0)).ravel()[: d.n_shared]; Y.append(np.log1p(v))
        P_by.setdefault(dn, {})[t] = v
    Y = np.vstack(Y); a, b = np.array([c[1] for c in combos]), np.array([c[0] for c in combos])
    for tag, mask in (("informative", d.inf), ("top_half_by_mean", np.asarray(d.Xn[:, : d.n_shared].mean(0)).ravel() >= np.median(np.asarray(d.Xn[:, : d.n_shared].mean(0)).ravel()))):
        ft, fd, fr = two_way(Y[:, mask], a, b); rng = np.random.default_rng(0)
        bs = np.array([[np.median(x[rng.integers(0, len(x), len(x))]) for x in (ft, fd, fr)] for _ in range(1000)])
        out.append(dict(gene_set=tag, n_genes=int(mask.sum()), n_donor_type_profiles=len(combos), var_type=float(np.median(ft)), var_type_lo=float(np.percentile(bs[:, 0], 2.5)), var_type_hi=float(np.percentile(bs[:, 0], 97.5)),
                        var_donor=float(np.median(fd)), var_donor_lo=float(np.percentile(bs[:, 1], 2.5)), var_donor_hi=float(np.percentile(bs[:, 1], 97.5)), var_resid=float(np.median(fr))))
    for dn, tv in P_by.items():
        ts = sorted(tv); M = np.vstack([tv[t] for t in ts]); rr = d.R[ts]; inf = d.inf & ((np.sort(rr, 0)[-1] >= 2 * np.maximum(np.sort(rr, 0)[-2], 1e-9)) & (rr.max(0) > 0))
        acc.append(dict(donor=dn, n_types=len(ts), n_cells=int((d.donor == dn).sum()), n_genes=int(inf.sum()), rna_agree=float((M.argmax(0)[inf] == rr.argmax(0)[inf]).mean())))


def main(limit):
    rows, gains, byt, summ, terc, d3, d4, d5, dacc, ceil = [], [], [], [], [], [], [], [], [], []
    for name in list(DEV) + MULTI:
        if limit and name not in limit: continue
        t0 = time.time(); d = load_dev(name) if name in DEV else load_multiome(name)
        log(f"{name}: {len(d.lab)} cells, {len(d.types)} types, {len(d.genes)} genes, panel {len(d.panel)}")
        run_d1(d, rows, gains)
        run_d2(d, byt, summ, terc)
        if name in MULTI:
            ceil.append(dict(dataset=name, **{f"seed{i}": v for i, v in enumerate(rna_ceiling(d))})); run_d3(d, d3)
        if name in ("COAD", "NSCLC"): run_d4(d, d4)
        if name == "bone_marrow": run_d5(d, d5, dacc)
        log(f"{name} done ({time.time() - t0:.0f}s)"); del d
    for n, r in [("d1_curves", rows), ("d1_gain", gains), ("d2_by_type", byt), ("d2_summary", summ), ("d2_terciles", terc), ("d3_summary", d3), ("d4_labels", d4), ("d5_variance", d5), ("d5_donor_accuracy", dacc), ("d1_rna_ceiling", ceil)]:
        if r: pd.DataFrame(r).to_csv(RES / f"{n}.csv", index=False)
    log("done")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--only", nargs="*"); main(ap.parse_args().only)
