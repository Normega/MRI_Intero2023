#!/usr/bin/env python
"""
intero2023_loc_p.py -- EXPLORATORY LOC-P (Preregistration/localizer_deviations.md, 2026-12-01): is the LOC-L
"no gain in interoceptive cortex" bound robust to measurement error in block depth?

  python Scripts/intero2023_loc_p.py      (needs $OUT/loc_c3/locq/reliability.json from intero2023_loc_q.py physio)

(a) Errors-in-variables (method-of-moments) correction of the pooled P1 (run fixed effects), participant-cluster
bootstrap; reliability scenarios worst case / split-half / grid; tipping points. (b) Pooled depth-matched pairs.
Outputs: Analysis/results/EXPLORATORY_LOC_P_{eiv,tipping,matched}.csv
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
SEED, NB, DELTA, CALIPER = 20261201, 2000, 0.05, 0.15
IC = ["caren_PIns", "caren_COper", "caren_SM"]
ROIS = IC + ["caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm"]
COLS = ["intero", "match", "depth_ours", "rate_ours", "depth_2023", "rate_2023"]


def pooled():
    G = pd.read_csv(os.path.join(g.OUT, "loc_c3", "block_physio", "block_model_table.csv"))
    bo = pd.read_csv(os.path.join(g.OUT, "loc_c3", "locl", "betas_ours.csv"))[["subject", "run", "block_index"] + IC]
    o = G.merge(bo, on=["subject", "run", "block_index"], validate="1:1")
    assert len(o) == len(G)
    o = o.assign(dataset="ours", pid="o_" + o.subject, run_id="o_" + o.subject + "_" + o.run.astype(str))
    I = pd.read_csv(os.path.join(g.OUT, "farb2023", "block", "block_model_table.csv"))
    I = I[(I.variant == "base") & I.condition.isin(["intero", "extero", "match"]) & (I.n_vol >= 12)]
    b3 = pd.read_csv(os.path.join(g.OUT, "loc_c3", "locl", "betas_2023.csv")).rename(columns={"pid": "subject"})
    f = I.merge(b3[["subject", "ses", "run", "cond2023", "rep"] + IC], on=["subject", "ses", "run", "cond2023", "rep"], validate="1:1")
    assert len(f) == len(I)
    f = f.assign(dataset="2023", pid="f_" + f.subject.astype(str), run_id="f_" + f.run_id.astype(str))
    keep = ["dataset", "pid", "run_id", "condition", "c_logdepth", "c_lograte", "c_logrvt"] + ROIS
    return pd.concat([o[keep], f[keep]], ignore_index=True)


def design(P):
    X = pd.DataFrame({"intero": (P.condition == "intero").astype(float), "match": (P.condition == "match").astype(float)})
    for ds in ("ours", "2023"):
        k = (P.dataset == ds).astype(float)
        X[f"depth_{ds}"] = P.c_logdepth * k; X[f"rate_{ds}"] = P.c_lograte * k
    X = X[COLS]
    Xd = X - X.groupby(P.run_id.values).transform("mean")
    return Xd.values


def per_participant(P, roi):
    """Additive pieces per participant: X'X, X'y, block counts and depth sums of squares per data set."""
    Xd = design(P)
    y = P[roi].values; yd = y - pd.Series(y).groupby(P.run_id.values).transform("mean").values
    parts = {}
    for pid, ix in P.groupby("pid").indices.items():
        Xi, yi = Xd[ix], yd[ix]
        ds = P.dataset.values[ix[0]]
        parts[pid] = dict(ds=ds, XtX=Xi.T @ Xi, Xty=Xi.T @ yi, n=len(ix),
                          ss=float((P.c_logdepth.values[ix] ** 2).sum()))
    return parts


def eiv_fit(XtX, Xty, n_ds, ss_ds, rho):
    """Method-of-moments EIV: subtract n_ds * sigma_u^2 at each data set's depth column."""
    A = XtX.copy(); ok = True
    for ds, col in (("ours", 2), ("2023", 4)):
        var_d = ss_ds[ds] / n_ds[ds]
        su = (1 - rho[ds]) * var_d * n_ds[ds]
        # identification: residual SS of the depth column given the others must exceed the error SS
        others = [c for c in range(A.shape[0]) if c != col]
        Aoo = A[np.ix_(others, others)]; Aod = A[others, col]
        resid_ss = A[col, col] - Aod @ np.linalg.solve(Aoo, Aod)
        if resid_ss - su <= 0:
            ok = False
        A[col, col] -= su
    b = np.linalg.solve(A, Xty)
    return b, ok


def run_scenario(parts, rho, rng_idx):
    pids = list(parts)
    ds_of = np.array([parts[p]["ds"] for p in pids])
    XtX = np.stack([parts[p]["XtX"] for p in pids]); Xty = np.stack([parts[p]["Xty"] for p in pids])
    n = np.array([parts[p]["n"] for p in pids]); ss = np.array([parts[p]["ss"] for p in pids])

    def agg(w):
        A = np.tensordot(w, XtX, 1); v = w @ Xty
        n_ds = {d: float(w[ds_of == d] @ n[ds_of == d]) for d in ("ours", "2023")}
        ss_ds = {d: float(w[ds_of == d] @ ss[ds_of == d]) for d in ("ours", "2023")}
        return eiv_fit(A, v, n_ds, ss_ds, rho)
    b, ok = agg(np.ones(len(pids)))
    boots, oks = [], []
    for w in rng_idx:
        bb, o = agg(w); boots.append(bb[0]); oks.append(o)
    boots = np.array(boots); oks = np.array(oks)
    return b, ok, boots, oks


def boot_weights(parts, rng):
    """Participant-cluster bootstrap within data set: multiplicity weights, NB x participants."""
    pids = list(parts); ds_of = np.array([parts[p]["ds"] for p in pids])
    W = np.zeros((NB, len(pids)))
    for d in ("ours", "2023"):
        ix = np.flatnonzero(ds_of == d)
        draws = rng.integers(0, len(ix), (NB, len(ix)))
        for k in range(NB):
            np.add.at(W[k], ix[draws[k]], 1.0)
    return W


def main():
    P = pooled()
    rel = json.load(open(os.path.join(g.OUT, "loc_c3", "locq", "reliability.json")))
    rho_sh = float(rel["reliability_logmedian"])
    scen = {"worst case (.13 / .43)": dict(ours=.13, **{"2023": .43}),
            f"split-half ours ({rho_sh:.2f}) / 2023 .43": dict(ours=min(rho_sh, 1.0), **{"2023": .43}),
            "no correction (rho 1)": dict(ours=1.0, **{"2023": 1.0})}
    for r in (.8, .6, .5, .4, .3, .2, .13):
        scen[f"common rho {r}"] = dict(ours=r, **{"2023": r})
    rng = np.random.default_rng(SEED)
    rows, tip = [], []
    W = None
    for roi in ROIS:
        parts = per_participant(P, roi)
        if W is None:
            W = boot_weights(parts, rng)
        for name, rho in scen.items():
            b, ok, boots, oks = run_scenario(parts, rho, W)
            lo, hi = np.percentile(boots, [5, 95])
            ident = ok and (1 - oks.mean()) <= 0.10
            rows.append(dict(roi=roi, scenario=name, rho_ours=rho["ours"], rho_2023=rho["2023"],
                             intero_minus_extero=b[0], ci90_lo=lo, ci90_hi=hi, boot_se=boots.std(ddof=1),
                             depth_slope_ours=b[2], depth_slope_2023=b[4], identified=bool(ident),
                             pct_boot_unidentified=100 * (1 - oks.mean()),
                             nonsup_holds=bool(ident and hi < DELTA) if roi in IC else np.nan))
        if roi in IC:
            for r in np.round(np.arange(1.0, 0.04, -0.01), 2):
                b, ok, boots, oks = run_scenario(parts, dict(ours=r, **{"2023": r}), W)
                tip.append(dict(roi=roi, rho_common=r, est=b[0], ci90_hi=np.percentile(boots, 95),
                                identified=bool(ok and (1 - oks.mean()) <= 0.10)))
    R = pd.DataFrame(rows)
    R["n_participants"] = P.pid.nunique(); R["n_blocks"] = len(P)
    T = pd.DataFrame(tip)
    summ = []
    for roi, d in T.groupby("roi"):
        d = d.sort_values("rho_common", ascending=False)
        fail = d[(d.ci90_hi >= DELTA) | ~d.identified]
        zero = d[d.est >= 0]
        unid = d[~d.identified]
        summ.append(dict(roi=roi, tipping_rho_bound=fail.rho_common.iloc[0] if len(fail) else np.nan,
                         tipping_rho_estimate_zero=zero.rho_common.iloc[0] if len(zero) else np.nan,
                         highest_rho_unidentified=unid.rho_common.iloc[0] if len(unid) else np.nan))
    T.to_csv(os.path.join(g.OUT, "loc_c3", "locq", "loc_p_tipping_grid.csv"), index=False)
    S = pd.DataFrame(summ)
    R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_P_eiv.csv"), index=False)
    S.to_csv(os.path.join(RD, "EXPLORATORY_LOC_P_tipping.csv"), index=False)
    print(R[R.roi.isin(IC)].round(4).to_string()); print(S.to_string())
    print(R[~R.roi.isin(IC) & R.scenario.str.startswith(("worst", "no corr", "split"))].round(4).to_string())

    # (b) pooled depth-matched pairs
    pairs = []
    for (ds, pid), d in P[P.condition.isin(["intero", "extero"])].groupby(["dataset", "pid"]):
        a, b = d[d.condition == "intero"], d[d.condition == "extero"]
        if not len(a) or not len(b):
            continue
        cost = np.abs(a.c_logrvt.values[:, None] - b.c_logrvt.values[None, :])
        ia, ib = linear_sum_assignment(cost)
        for i, j in zip(ia, ib):
            if cost[i, j] <= CALIPER:
                ra, rb = a.iloc[i], b.iloc[j]
                pairs.append(dict(dataset=ds, pid=pid, d_logrvt=ra.c_logrvt - rb.c_logrvt,
                                  d_logdepth=ra.c_logdepth - rb.c_logdepth, **{r: ra[r] - rb[r] for r in IC}))
    Q = pd.DataFrame(pairs); Sm = Q.groupby(["dataset", "pid"]).mean(numeric_only=True).reset_index()
    out = []
    for subset in ("pooled", "ours", "2023"):
        d = Sm if subset == "pooled" else Sm[Sm.dataset == subset]
        for v in ["d_logrvt", "d_logdepth"] + IC:
            y = d[v]; n = len(y); m = y.mean(); sd = y.std(ddof=1); se = sd / np.sqrt(n)
            t = m / se; tc = stats.t.ppf(.975, n - 1)
            out.append(dict(subset=subset, measure=("balance: " if v.startswith("d_") else "matched Intero - Extero: ") + v,
                            n_participants=n, n_pairs=int(len(Q) if subset == "pooled" else (Q.dataset == subset).sum()),
                            mean=m, ci_lo=m - tc * se, ci_hi=m + tc * se, ci90_hi=m + stats.t.ppf(.95, n - 1) * se,
                            dz=m / sd, t=t, p=2 * stats.t.sf(abs(t), n - 1)))
    M = pd.DataFrame(out)
    k = M.index[(M.subset == "pooled") & M.measure.str.startswith("matched")]
    o = M.loc[k, "p"].sort_values(); adj = np.minimum(1, np.maximum.accumulate(o.values * np.arange(len(o), 0, -1)))
    M["p_holm3"] = np.nan; M.loc[o.index, "p_holm3"] = adj
    M.to_csv(os.path.join(RD, "EXPLORATORY_LOC_P_matched.csv"), index=False)
    print(M.round(4).to_string())


if __name__ == "__main__":
    main()
