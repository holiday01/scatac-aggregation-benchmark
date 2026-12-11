"""Step 1a: cross-cell depth-signal curves (global and per-gene alpha) on the dev count matrices."""
from common import *

rows, curve, genes_out = [], [], []
for name in COHORTS:
    D = load_dev(name)
    X, lab, dep = D["X"], D["lab"], D["dep"]
    log(f"{name}: {X.shape}, depth mapped {np.isfinite(dep).mean():.1%}")
    rsum = np.asarray(X.sum(1)).ravel()
    for t in D["types"]:
        m = np.where((lab == t) & np.isfinite(dep) & (dep > 0))[0]
        d, r = dep[m], rsum[m]
        ok = is_eligible(d)
        base = dict(cohort=name, cell_type=t, n_cells=len(m), median_depth=float(np.median(d)),
                    depth_p95_p5=float(np.quantile(d, .95) / np.quantile(d, .05)), eligible=ok)
        if not ok:
            rows.append(base); log(f"  {t}: not eligible (n={len(m)})"); continue
        al = global_alpha(d, r)
        boots = []
        for s in SEEDS:
            rng = np.random.default_rng(s)
            for _ in range(N_BOOT_PER_SEED):
                i = rng.integers(0, len(m), len(m)); boots.append(global_alpha(d[i], r[i]))
        b = depth_bins(d)
        for k in range(NBINS):
            q = b == k
            curve.append(dict(cohort=name, cell_type=t, bin=k, mean_depth=float(d[q].mean()), mean_rowsum=float(r[q].mean()), n=int(q.sum())))
        # per gene
        Xt = X[m].tocsr()
        tot = np.asarray(Xt.sum(0)).ravel(); g = np.where(tot >= 50)[0]
        ga = gene_alpha(Xt, d, g)
        mu = tot[g] / len(m)
        ter = np.digitize(mu, np.quantile(mu, [1 / 3, 2 / 3]))
        med = []
        for s in SEEDS:
            rng = np.random.default_rng(s)
            for _ in range(N_BOOT_GENE_PER_SEED):
                i = rng.integers(0, len(m), len(m))
                ga_b = gene_alpha(Xt[i], d[i], g); med.append(np.median(ga_b))
        rows.append(dict(**base, alpha_global=al, alpha_lo=float(np.percentile(boots, 2.5)), alpha_hi=float(np.percentile(boots, 97.5)),
                         n_genes=len(g), gene_alpha_median=float(np.median(ga)), gene_alpha_q25=float(np.quantile(ga, .25)),
                         gene_alpha_q75=float(np.quantile(ga, .75)), gene_median_lo=float(np.percentile(med, 2.5)),
                         gene_median_hi=float(np.percentile(med, 97.5)),
                         gene_alpha_low_acc=float(np.median(ga[ter == 0])), gene_alpha_mid_acc=float(np.median(ga[ter == 1])),
                         gene_alpha_high_acc=float(np.median(ga[ter == 2]))))
        genes_out.append(pd.DataFrame(dict(cohort=name, cell_type=t, gene=D["genes"][g], mean=mu, tertile=ter, alpha=ga)))
        log(f"  {t}: n={len(m)} alpha={al:.3f} [{rows[-1]['alpha_lo']:.3f}, {rows[-1]['alpha_hi']:.3f}]  gene median {np.median(ga):.3f} "
            f"low/mid/high acc {rows[-1]['gene_alpha_low_acc']:.2f}/{rows[-1]['gene_alpha_mid_acc']:.2f}/{rows[-1]['gene_alpha_high_acc']:.2f}")
R = pd.DataFrame(rows); R.to_csv(RES / "step1a_alpha_by_type.csv", index=False)
pd.DataFrame(curve).to_csv(RES / "step1a_curves.csv", index=False)
pd.concat(genes_out).to_csv(RES / "step1a_gene_alpha.csv.gz", index=False)
log("done")
