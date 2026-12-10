#!/usr/bin/env python
"""
intero2023_loc_x.py -- EXPLORATORY LOC-X (Preregistration/localizer_deviations.md, 2026-12-10): the depth slope
pooled across data sets (ours LOC-G, 2023 LOC-I, breathing-run E21 epochs). Logged and committed (df0c185) before
any value was computed.

  python Scripts/intero2023_loc_t.py tables && python Scripts/intero2023_loc_x.py && Rscript Scripts/intero2023_loc_x_mixed.R

(c) Two-stage: per participant OLS of y on run dummies + condition dummies + z_depth + z_rate (>= 3 residual df,
    full rank); DerSimonian-Laird random-effects meta-analysis within data set and across the three data sets.
(d) Reliability grid: per data set, LOC-P's method-of-moments EIV on the run-demeaned design (condition + depth +
    rate), depth error variance (1 - rho) Var(c_logdepth); corrected slope, corrected unique R2 of depth,
    identification flag; participant-cluster bootstrap 90% CI (2,000, seed 20261210).
z = run-centred value / its SD over the data set's blocks.
Tables: Analysis/results/EXPLORATORY_LOC_X_{meta,reliability}.csv
"""
import os, sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
import intero2023_loc_t as T
warnings.simplefilter("ignore")
RD = os.path.join(g.REPO, "Analysis", "results")
SEED, NB = 20261210, 2000
ROIS = ["caren_AInsL", "caren_AInsR", "caren_dACC", "cortex_gm", "caren_PIns", "caren_COper", "caren_SM"]
DSNAME = {"ours": "ours (LOC-G)", "2023": "2023 (LOC-I)", "e21": "breathing runs (E21)"}
GRID = [1.0, .8, .6, .5, .4, .3, .2, .13]


def load(ds):
    d = pd.read_csv(os.path.join(T.OD, f"input_{ds}.csv"))
    d["z_depth"] = d.c_logdepth / d.c_logdepth.std(); d["z_rate"] = d.c_lograte / d.c_lograte.std()
    return d


def dl_meta(b, se):
    w = 1 / se ** 2; bf = (w * b).sum() / w.sum()
    Q = (w * (b - bf) ** 2).sum(); k = len(b)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (se ** 2 + tau2); est = (ws * b).sum() / ws.sum(); s = np.sqrt(1 / ws.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    return dict(estimate=est, se=s, ci_lo=est - 1.96 * s, ci_hi=est + 1.96 * s, p=2 * stats.norm.sf(abs(est / s)),
                tau=np.sqrt(tau2), I2=I2, Q=Q, k=k)


def two_stage():
    rows, per = [], {}
    for ds in DSNAME:
        d = load(ds)
        lv = T.LEVELS[ds]
        for roi in ROIS:
            sl = []
            for s, x in d.groupby("pid"):
                D = np.column_stack([pd.get_dummies(x.run_id).values.astype(float)] +
                                    [(x.condition == c).values.astype(float) for c in lv[1:]] +
                                    [x.z_depth.values, x.z_rate.values])
                D = D[:, D.any(0)]
                r = np.linalg.matrix_rank(D)
                if r < D.shape[1] or len(x) - r < 3:
                    continue
                coef, *_ = np.linalg.lstsq(D, x[roi].values, rcond=None)
                res = x[roi].values - D @ coef
                s2 = res @ res / (len(x) - r)
                cov = s2 * np.linalg.inv(D.T @ D)
                sl.append((coef[-2], np.sqrt(cov[-2, -2])))
            b, se = np.array(sl).T
            per[(ds, roi)] = (b, se)
            m = dl_meta(b, se)
            tt = stats.ttest_1samp(b, 0)
            rows.append(dict(level="within data set", dataset=DSNAME[ds], roi=roi, n_participants=len(b), **m,
                             mean_of_slopes=b.mean(), mean_t=tt.statistic, mean_p=tt.pvalue,
                             pct_negative=100 * (b < 0).mean()))
    R = pd.DataFrame(rows)
    for roi in ROIS:
        x = R[(R.roi == roi) & (R.level == "within data set")]
        m = dl_meta(x.estimate.values, x.se.values)
        rows.append(dict(level="across data sets", dataset="all three", roi=roi, n_participants=int(x.n_participants.sum()), **m))
    R = pd.DataFrame(rows)
    R["units"] = "PSC per within-data-set SD of run-centred log depth"
    R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_X_meta.csv"), index=False)
    print(R[["level", "dataset", "roi", "n_participants", "estimate", "ci_lo", "ci_hi", "p", "tau", "I2", "mean_of_slopes", "mean_p", "pct_negative"]].round(4).to_string())


def eiv_grid():
    rel_ours = float(json.load(open(os.path.join(g.OUT, "loc_c3", "locq", "reliability.json")))["reliability_logmedian"])
    own = {"ours": ("own: LOC-Q split-half", rel_ours), "2023": ("own: same-condition block r (lower bound)", .43),
           "e21": ("own: E16a lambda", .64)}
    rng = np.random.default_rng(SEED)
    rows = []
    for ds in DSNAME:
        d = load(ds)
        X, S = T.design(d, ds)            # run-demeaned [condition dummies, depth, rate]
        jd = S["B"][0]
        sd_d = d.c_logdepth.std()
        var_d = float((d.c_logdepth ** 2).mean())
        u, W = T.boot_weights(d.pid.values, rng)
        idx = [np.flatnonzero(d.pid.values == p) for p in u]
        for roi in ROIS:
            y = T.demean(d[roi].values[:, None], d.run_id.values)[:, 0]
            parts = [(X[ix].T @ X[ix], X[ix].T @ y[ix], float(y[ix] @ y[ix]), len(ix),
                      float((d.c_logdepth.values[ix] ** 2).sum())) for ix in idx]
            XtX = np.stack([p[0] for p in parts]); Xty = np.stack([p[1] for p in parts])
            yty = np.array([p[2] for p in parts]); nn = np.array([p[3] for p in parts], float)
            ssd = np.array([p[4] for p in parts])

            def fit(w, rho):
                A = np.tensordot(w, XtX, 1); v = w @ Xty; yy = w @ yty; n = w @ nn
                su = (1 - rho) * (w @ ssd) / n * n
                oth = [c for c in range(A.shape[0]) if c != jd]
                resid = A[jd, jd] - A[oth, jd] @ np.linalg.solve(A[np.ix_(oth, oth)], A[oth, jd])
                A2 = A.copy(); A2[jd, jd] -= su
                bvec = np.linalg.solve(A2, v)
                ok = resid - su > 0
                ur2 = bvec[jd] ** 2 * (resid - su) / yy if ok else np.nan
                return bvec[jd], ur2, ok
            scen = [(f"rho {r}", r) for r in GRID] + [own[ds]]
            for name, rho in scen:
                b, ur2, ok = fit(np.ones(len(u)), rho)
                bt = np.array([fit(w, rho) for w in W])
                okb = bt[:, 2].astype(bool)
                ident = ok and (1 - okb.mean()) <= 0.10
                rows.append(dict(dataset=DSNAME[ds], roi=roi, scenario=name, rho=rho, depth_slope=b,
                                 depth_slope_per_sd=b * sd_d,
                                 ci90_lo=np.percentile(bt[okb, 0], 5) * sd_d if okb.any() else np.nan,
                                 ci90_hi=np.percentile(bt[okb, 0], 95) * sd_d if okb.any() else np.nan,
                                 unique_r2_depth=ur2,
                                 ur2_ci90_lo=np.nanpercentile(bt[okb, 1], 5) if okb.any() else np.nan,
                                 ur2_ci90_hi=np.nanpercentile(bt[okb, 1], 95) if okb.any() else np.nan,
                                 identified=bool(ident), pct_boot_unidentified=100 * (1 - okb.mean()),
                                 sd_measured_depth=sd_d, n_participants=len(u), n_blocks=len(d)))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(RD, "EXPLORATORY_LOC_X_reliability.csv"), index=False)
    pd.set_option("display.width", 250)
    print(R[["dataset", "roi", "scenario", "depth_slope_per_sd", "ci90_lo", "ci90_hi", "unique_r2_depth", "ur2_ci90_lo", "ur2_ci90_hi", "identified"]].round(4).to_string())


if __name__ == "__main__":
    two_stage()
    eiv_grid()
