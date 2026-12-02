#!/usr/bin/env python
"""
intero2023_loc_p_variant.py -- LOC-P post hoc variant (Preregistration/localizer_deviations.md, 2026-12-01): EIV
correction applied only to our depth column (2023 depth at rho = 1), pooled and ours-only.
  python Scripts/intero2023_loc_p_variant.py  ->  Analysis/results/EXPLORATORY_LOC_P_variant.csv
"""
import os, sys, json
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_loc_p as LP
g = LP.g


def main():
    P = LP.pooled()
    rel = json.load(open(os.path.join(g.OUT, "loc_c3", "locq", "reliability.json")))
    rho_sh = float(rel["reliability_logmedian"])
    rhos = [("worst case .13", .13), (f"split-half {rho_sh:.2f}", rho_sh)] + [(f"rho {r}", r) for r in (1.0, .8, .6, .5, .4, .3, .2)]
    rows = []
    for subset, D in (("pooled (2023 uncorrected)", P), ("ours only", P[P.dataset == "ours"].reset_index(drop=True))):
        rng = np.random.default_rng(LP.SEED); W = None
        for roi in LP.ROIS:
            parts = LP.per_participant(D, roi)
            if subset == "ours only":
                for p in parts.values():   # drop the empty 2023 columns
                    keep = [0, 1, 2, 3]
                    p["XtX"] = p["XtX"][np.ix_(keep, keep)]; p["Xty"] = p["Xty"][keep]
            if W is None:
                W = LP.boot_weights(parts, rng)
            for name, r in rhos:
                rho = dict(ours=r, **{"2023": 1.0})
                if subset == "ours only":
                    b, ok, boots, oks = run_ours(parts, r, W)
                else:
                    b, ok, boots, oks = LP.run_scenario(parts, rho, W)
                lo, hi = np.percentile(boots, [5, 95])
                ident = ok and (1 - oks.mean()) <= 0.10
                rows.append(dict(subset=subset, roi=roi, scenario=name, rho_ours=r, intero_minus_extero=b[0],
                                 ci90_lo=lo, ci90_hi=hi, depth_slope_ours=b[2], identified=bool(ident),
                                 pct_boot_unidentified=100 * (1 - oks.mean()),
                                 nonsup_holds=bool(ident and hi < LP.DELTA) if roi in LP.IC else np.nan,
                                 n_participants=D.pid.nunique(), n_blocks=len(D)))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(LP.RD, "EXPLORATORY_LOC_P_variant.csv"), index=False)
    print(R.round(4).to_string())


def run_ours(parts, r, W):
    pids = list(parts)
    XtX = np.stack([parts[p]["XtX"] for p in pids]); Xty = np.stack([parts[p]["Xty"] for p in pids])
    n = np.array([parts[p]["n"] for p in pids]); ss = np.array([parts[p]["ss"] for p in pids])

    def fit(w):
        A = np.tensordot(w, XtX, 1); v = w @ Xty
        nn, sss = float(w @ n), float(w @ ss)
        su = (1 - r) * sss
        others = [0, 1, 3]
        resid = A[2, 2] - A[others, 2] @ np.linalg.solve(A[np.ix_(others, others)], A[others, 2])
        ok = resid - su > 0
        A = A.copy(); A[2, 2] -= su
        return np.linalg.solve(A, v), ok
    b, ok = fit(np.ones(len(pids)))
    bs = [fit(w) for w in W]
    return b, ok, np.array([x[0][0] for x in bs]), np.array([x[1] for x in bs])


if __name__ == "__main__":
    main()
