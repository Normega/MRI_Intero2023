#!/usr/bin/env python
"""
intero2023_explore_e35_depth_noise.py -- EXPLORATORY E35 (Preregistration/deviations.md, 2026-12-22): Paced - Free at
equal breathing with depth corrected for measurement noise (method-of-moments errors-in-variables, as LOC-P).

  Rscript Scripts/intero2023_explore_e35_noise.R          # per-epoch noise, $OUT/e35/epoch_noise.csv
  python  Scripts/intero2023_explore_e35_depth_noise.py   # -> Analysis/results/EXPLORATORY_E35_depth_noise.csv
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import intero2023_glm_common as g
SEED, NB = 20261222, 10000
ROIS = ["cortex_gm", "caren_PIns", "caren_COper", "caren_SM", "caren_AInsL", "caren_AInsR", "caren_dACC", "ieat_ACCsphere"]


def rv(A, c):
    """Residual SS of column c given the other columns (A: ... x 3 x 3 cross-products)."""
    o = [i for i in range(3) if i != c]
    return A[..., c, c] - np.einsum("...i,...i", A[..., o, c], np.linalg.solve(A[..., o, :][..., :, o], A[..., o, c][..., None])[..., 0])


def main():
    d = pd.read_csv(os.path.join(g.OUT, "e23", "epoch_model_table.csv"))
    d = d.merge(pd.read_csv(os.path.join(g.OUT, "e35", "epoch_noise.csv")), on=["subject", "bids_entity", "type", "epoch_index"], validate="1:1")
    assert len(d) == 528 and d.subject.nunique() == 27
    run = d.subject + d.bids_entity; n_run = run.map(run.value_counts()).values
    X = pd.DataFrame(dict(paced=(d.type == "paced").astype(float), depth=d.c_logdepth, rate=d.c_lograte))
    X = (X - X.groupby(run.values).transform("mean")).values
    Y = d[ROIS].values; Y = Y - pd.DataFrame(Y).groupby(run.values).transform("mean").values
    k = 1 - 1 / n_run; ids = list(d.groupby("subject").indices.values())
    XX = np.stack([X[i].T @ X[i] for i in ids]); XY = np.stack([X[i].T @ Y[i] for i in ids])
    U = np.array([[(d.u2_amp.values[i] * k[i]).sum()] for i in ids])[:, 0]
    rng = np.random.default_rng(SEED)
    W = np.stack([np.bincount(rng.integers(0, len(ids), len(ids)), minlength=len(ids)) for _ in range(NB)]).astype(float)
    A0, B0, U0 = XX.sum(0), XY.sum(0), U.sum(); A, B, UB = np.tensordot(W, XX, 1), np.tensordot(W, XY, 1), W @ U
    rel = 1 - U0 / rv(A0, 1); print("depth reliability beyond type and rate: %.3f" % rel, "| of total within-run depth variance: %.3f" % (1 - U0 / A0[1, 1]))

    def fit(A, B, ud, ur):
        A = A.copy(); ok = (rv(A, 1) > ud) & (rv(A, 2) > ur)
        A[..., 1, 1] -= ud; A[..., 2, 2] -= ur
        ok &= np.linalg.eigvalsh(A)[..., 0] > 0
        return np.linalg.solve(A, B), ok
    un = lambda A, B: B[..., 0, :] / A[..., 0, 0][..., None]
    u0, ub = un(A0, B0), un(A, B); rows = []

    def add(name, role, rd, rr, ud0, ud, ur0, ur):
        b0, ok0 = fit(A0, B0, ud0, ur0); b, ok = fit(A, B, ud, ur); bad = 100 * (1 - ok.mean()); idd = bool(ok0 and bad <= 10); b = b[ok]
        for j, r in enumerate(ROIS):
            lo, hi = np.percentile(b[:, 0, j], [2.5, 97.5]); sh = 1 - b[:, 0, j] / ub[ok][:, j]
            rows.append(dict(roi=r, scenario=name, role=role, depth_reliability=rd, rate_reliability=rr, unadjusted=u0[j], paced_minus_free=b0[0, j], ci_lo=lo, ci_hi=hi,
                             share_removed=1 - b0[0, j] / u0[j], share_lo=np.percentile(sh, 2.5), share_hi=np.percentile(sh, 97.5), depth_slope=b0[1, j], rate_slope=b0[2, j],
                             pct_draws_unidentified=bad, identified=idd, remains=bool(idd and hi < 0), n_participants=len(ids), n_epochs=len(d)))
    z = np.zeros(NB); rd0, rd = rv(A0, 1), rv(A, 1); rr0, rr = rv(A0, 2), rv(A, 2)
    add("no correction", "reference", 1, 1, 0, z, 0, z)
    add("depth corrected (estimated noise)", "primary", rel, 1, U0, UB, 0, z)
    for q in (.75, .5):
        add(f"depth corrected, rate at reliability {q}", "secondary", rel, q, U0, UB, (1 - q) * rr0, (1 - q) * rr)
    for q in np.round(np.arange(1, .195, -.05), 2):
        add(f"depth reliability {q:.2f}", "grid", q, 1, (1 - q) * rd0, (1 - q) * rd, 0, z)
    R = pd.DataFrame(rows); T = R[R.role == "grid"]
    fine = np.round(np.arange(1, .095, -.01), 2); tb, tz = {}, {}
    for q in fine:
        b0, ok0 = fit(A0, B0, (1 - q) * rd0, 0); b, ok = fit(A, B, (1 - q) * rd, z)
        hi = np.percentile(b[ok][:, 0], 97.5, axis=0)
        for j, r in enumerate(ROIS):
            if hi[j] >= 0: tb.setdefault(r, q)
            if b0[0, j] >= 0: tz.setdefault(r, q)
    R["reliability_where_ci_reaches_0"] = R.roi.map(tb); R["reliability_where_estimate_reaches_0"] = R.roi.map(tz)
    R.to_csv(os.path.join(g.REPO, "Analysis", "results", "EXPLORATORY_E35_depth_noise.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    print(R[R.role != "grid"].drop(columns=["role", "n_participants", "n_epochs"]).round(3).to_string())


if __name__ == "__main__":
    main()
