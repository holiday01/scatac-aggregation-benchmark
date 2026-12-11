"""Step 2: simulation with known truth. Profiles and per-type depth distributions from the dev count
matrices; counts ~ Poisson(scale * profile * depth^alpha_sim)."""
from common import *

ALPHAS = [0.6, 0.8, 1.0]
METHODS = ["raw_mean", "cpm_mean", "pseudobulk_cpm", "calibrated"]
BLOCK = 250


def profiles(D):
    X, lab, types, dep = D["X"], D["lab"], D["types"], D["dep"]
    ok = np.isfinite(dep) & (dep > 0); S = np.vstack([np.asarray(X[(lab == t) & ok].sum(0)).ravel() for t in types])
    g = np.where(S.sum(0) >= 10)[0]; P = S[:, g] / S[:, g].sum(1, keepdims=True)
    return P, g, ok


def simulate(P, scale, depth_by_type, alpha, rng, n_by_type):
    """per-type accumulators; returns the four estimators' profiles, row sums and alpha_hat inputs.
    scale: array (types,) multiplying depth^alpha (relative truth: one constant; absolute: type-specific)."""
    T, G = P.shape
    raw, cp, pool = np.zeros((T, G)), np.zeros((T, G)), np.zeros((T, G)); tot_sum = np.zeros(T)
    dall, rall, labs = [], [], []
    store = []
    for t in range(T):
        d = rng.choice(depth_by_type[t], n_by_type[t]); dall.append(d); labs += [t] * len(d)
        rs_t = np.empty(len(d))
        for s in range(0, len(d), BLOCK):
            lam = (scale[t] * d[s:s + BLOCK] ** alpha)[:, None] * P[t][None]
            x = rng.poisson(lam).astype(np.float32); r = x.sum(1); rs_t[s:s + BLOCK] = r
            raw[t] += x.sum(0); cp[t] += (x / np.maximum(r, 1)[:, None]).sum(0)
            store.append((t, d[s:s + BLOCK], x))
        rall.append(rs_t); tot_sum[t] = rs_t.sum()
        raw[t] /= len(d); cp[t] = cp[t] / len(d) * 1e4
    pool = np.vstack([raw[t] * n_by_type[t] for t in range(T)]); pool = pool / pool.sum(1, keepdims=True) * 1e6
    return raw, cp, pool, np.array(labs), np.concatenate(dall), np.concatenate(rall), store


def main():
    rows = []
    for name in COHORTS:
        D = load_dev(name)
        P, g, ok = profiles(D); types = D["types"]; T = len(types)
        dep, lab = D["dep"], D["lab"]; rsum = np.asarray(D["X"].sum(1)).ravel()
        dbt = [dep[(lab == t) & ok] for t in types]; n_by = [min(len(d), 1000) for d in dbt]
        truth_rel = P.argmax(0)
        med_d, med_r = np.median(dep[ok]), np.median(rsum[ok])
        for variant in ("relative", "absolute"):
            for a_sim in ALPHAS:
                if variant == "relative":
                    scale = np.full(T, med_r / med_d ** a_sim); truth = truth_rel
                else:
                    # type-specific expected row sum per unit depth^alpha, so type totals differ in the truth
                    scale = np.array([np.mean(rsum[(lab == t) & ok] / dep[(lab == t) & ok] ** a_sim) for t in types])
                    truth = (scale[:, None] * P).argmax(0)
                for s in SEEDS:
                    rng = np.random.default_rng([s, int(a_sim * 10), variant == "absolute"])
                    raw, cp, pool, labs, d, r, store = simulate(P, scale, dbt, a_sim, rng, n_by)
                    # alpha_hat: Step 1a estimator, median over eligible types
                    ah = [global_alpha(d[labs == t], r[labs == t]) for t in range(T) if is_eligible(d[labs == t])]
                    a_hat = float(np.median(ah)) if ah else 1.0
                    cal = np.zeros_like(raw)
                    for t, dd, x in store: cal[t] += (x / (dd ** a_hat)[:, None]).sum(0)
                    for t in range(T): cal[t] /= n_by[t]
                    md = np.array([d[labs == t].mean() for t in range(T)])
                    for m, Q in zip(METHODS, (raw, cp, pool, cal)):
                        arg = Q.argmax(0); share = np.bincount(arg, minlength=T) / arg.size
                        rows.append(dict(cohort=name, truth=variant, alpha_sim=a_sim, seed=s, alpha_hat=a_hat, n_eligible=len(ah), method=m,
                                         error=float((arg != truth).mean()), top_share=float(share.max()),
                                         rho_depth_share=float(B.spearmanr(md, share)[0]), n_genes=len(g)))
                log(f"{name} {variant} alpha_sim={a_sim}: " + "  ".join(f"{m} {np.mean([x['error'] for x in rows[-4 * len(SEEDS):] if x['method'] == m]):.4f}" for m in METHODS) + f"  alpha_hat~{np.mean([x['alpha_hat'] for x in rows[-4 * len(SEEDS):]]):.3f}")
        del D
    pd.DataFrame(rows).to_csv(RES / "step2_simulation.csv", index=False)
    log("done")


if __name__ == "__main__":
    main()
